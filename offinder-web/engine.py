"""Search backends for the Cas-OFFinder web app.

Two backends are provided:

* ``run_binary``  -- shells out to the compiled Cas-OFFinder 2.4 executable.
                     This is the real thing: OpenCL accelerated, genome scale.
* ``run_python``  -- a pure-Python fallback that implements the same search
                     (IUPAC pattern, both strands, mismatch count) so the UI
                     is usable before the binary is built. Small genomes only.

Both return the same list of dicts so the front end does not care which ran.
"""

import os
import re
import subprocess
import sys
import tempfile

# ---------------------------------------------------------------- IUPAC ----

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "N": "N",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D",
}


def revcomp(seq):
    return "".join(COMPLEMENT.get(c, "N") for c in reversed(seq.upper()))


def valid_pattern(seq):
    return bool(seq) and all(c in IUPAC for c in seq.upper())


# ------------------------------------------------------------ input file ----

def build_input_file(genome_path, pattern, queries):
    """Compose a Cas-OFFinder 2.4 input file.

    queries: list of (sequence, max_mismatches)
    """
    lines = [genome_path, pattern.upper()]
    for seq, mm in queries:
        lines.append("%s %d" % (seq.upper(), int(mm)))
    return "\n".join(lines) + "\n"


def parse_output(text, pattern_len):
    """Parse Cas-OFFinder's tab separated output into dicts."""
    hits = []
    for line in text.splitlines():
        line = line.rstrip("\n")
        if not line.strip():
            continue
        cols = re.split(r"\t+|\s{2,}| +", line.strip())
        if len(cols) < 6:
            continue
        query, chrom, pos, matched, strand, mm = cols[:6]
        try:
            pos = int(pos)
            mm = int(mm)
        except ValueError:
            continue
        hits.append({
            "query": query,
            "chrom": chrom,
            "position": pos,
            "sequence": matched,
            "strand": strand,
            "mismatches": mm,
            # lowercase letters mark mismatched bases in Cas-OFFinder output
            "mismatch_positions": [i for i, c in enumerate(matched) if c.islower()],
        })
    return hits


# -------------------------------------------------------- binary backend ----

def find_binary(explicit=None):
    """Locate a cas-offinder executable. Returns a path or None."""
    candidates = []
    if explicit:
        candidates.append(explicit)
    env = os.environ.get("CASOFFINDER_BIN")
    if env:
        candidates.append(env)

    here = os.path.dirname(os.path.abspath(__file__))
    parent = os.path.dirname(here)
    names = ["cas-offinder", "cas-offinder.exe"]
    for root in (here, parent, os.path.join(parent, "build"),
                 os.path.join(parent, "build", "Release")):
        for name in names:
            candidates.append(os.path.join(root, name))

    for path in candidates:
        if path and os.path.isfile(path) and os.access(path, os.X_OK | os.F_OK):
            return path

    # last resort: PATH
    from shutil import which
    for name in names:
        found = which(name)
        if found:
            return found
    return None


def kill_process(proc):
    """Stop a running search and everything it spawned."""
    if proc is None or proc.poll() is not None:
        return
    try:
        if os.name == "posix":
            import signal
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
        else:
            proc.terminate()
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass
    try:
        proc.wait(timeout=10)
    except Exception:
        try:
            proc.kill()
        except Exception:
            pass


def list_devices(binary):
    """Run the binary with no arguments to get its device list + version."""
    try:
        proc = subprocess.run([binary], capture_output=True, text=True, timeout=60)
    except Exception as exc:  # pragma: no cover - environment dependent
        return {"ok": False, "error": str(exc)}
    text = (proc.stdout or "") + (proc.stderr or "")
    version = None
    m = re.search(r"Cas-OFFinder\s+v([0-9.]+)", text)
    if m:
        version = m.group(1)
    devices = []
    for line in text.splitlines():
        m = re.match(r"\s*Type:\s*(\w+),\s*ID:\s*(\d+),\s*<(.+?)>\s*on\s*<(.+?)>", line)
        if m:
            devices.append({
                "type": m.group(1),
                "id": int(m.group(2)),
                "device": m.group(3),
                "platform": m.group(4),
            })
    return {"ok": True, "version": version, "devices": devices, "raw": text}


class Cancelled(Exception):
    """Raised when a search was stopped from the UI."""


def run_binary(binary, genome_path, pattern, queries, device="C", timeout=3600,
               on_start=None):
    """Run Cas-OFFinder and return (hits, log).

    on_start, if given, is called with the Popen object so the caller can stop
    the search later.
    """
    tmpdir = tempfile.mkdtemp(prefix="offinder-")
    in_path = os.path.join(tmpdir, "input.txt")
    out_path = os.path.join(tmpdir, "output.txt")
    with open(in_path, "w") as fh:
        fh.write(build_input_file(genome_path, pattern, queries))

    popen_kwargs = {"stdout": subprocess.PIPE, "stderr": subprocess.PIPE,
                    "text": True}
    if os.name == "posix":
        # own process group, so stopping kills the whole search, not just the
        # shell that started it
        popen_kwargs["start_new_session"] = True
    proc = subprocess.Popen([binary, in_path, device, out_path], **popen_kwargs)
    if on_start:
        on_start(proc)
    try:
        stdout, stderr = proc.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        kill_process(proc)
        raise
    log = (stderr or "") + (stdout or "")
    if proc.returncode is not None and proc.returncode < 0:
        raise Cancelled("Search stopped.")
    if "No OpenCL devices found" in log:
        # checked before the exit code so the user gets this wording rather
        # than a bare "exited with code 1"
        raise RuntimeError(
            "No OpenCL device of type '%s' is available on this machine, so "
            "nothing was searched. Pick a device type that is listed as "
            "available." % device)
    if proc.returncode != 0:
        raise RuntimeError("cas-offinder exited with code %d:\n%s"
                           % (proc.returncode, log.strip()))
    text = ""
    if os.path.isfile(out_path):
        with open(out_path) as fh:
            text = fh.read()
    return parse_output(text, len(pattern)), log


# -------------------------------------------------------- python backend ----

def read_fasta(path):
    """Yield (name, sequence) from a FASTA file, or from every FASTA in a dir."""
    paths = []
    if os.path.isdir(path):
        for name in sorted(os.listdir(path)):
            if name.lower().endswith((".fa", ".fasta", ".fna", ".txt")):
                paths.append(os.path.join(path, name))
    else:
        paths.append(path)

    for p in paths:
        name = None
        chunks = []
        with open(p) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name is not None:
                        yield name, "".join(chunks).upper()
                    name = line[1:].strip().split()[0] if line[1:].strip() else os.path.basename(p)
                    chunks = []
                else:
                    chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks).upper()


def _compile_pattern(pattern):
    """Return a list of allowed-base sets, one per position."""
    return [set(IUPAC[c]) for c in pattern.upper()]


def _scan(seq, chrom, offset, pattern_sets, queries_sets, queries_raw,
          thresholds, strand, hits, limit, cancel=None):
    plen = len(pattern_sets)
    n = len(seq)
    for i in range(n - plen + 1):
        if cancel is not None and (i & 0xFFFF) == 0 and cancel.is_set():
            raise Cancelled("Search stopped.")
        window = seq[i:i + plen]
        ok = True
        for j, allowed in enumerate(pattern_sets):
            if window[j] not in allowed:
                ok = False
                break
        if not ok:
            continue
        for qi, qsets in enumerate(queries_sets):
            mm = 0
            thr = thresholds[qi]
            positions = []
            for j, allowed in enumerate(qsets):
                if window[j] not in allowed:
                    mm += 1
                    positions.append(j)
                    if mm > thr:
                        break
            if mm <= thr:
                shown = "".join(c.lower() if k in positions else c
                                for k, c in enumerate(window))
                if strand == "-":
                    pos = n - i - plen
                    shown_out = shown
                else:
                    pos = i
                    shown_out = shown
                hits.append({
                    "query": queries_raw[qi],
                    "chrom": chrom,
                    "position": offset + pos,
                    "sequence": shown_out,
                    "strand": strand,
                    "mismatches": mm,
                    "mismatch_positions": positions,
                })
                if len(hits) >= limit:
                    return


def run_python(genome_path, pattern, queries, limit=200000, cancel=None):
    """Pure-Python equivalent of the Cas-OFFinder search. Small genomes only."""
    pattern_sets = _compile_pattern(pattern)
    queries_raw = [q[0].upper() for q in queries]
    queries_sets = [_compile_pattern(q[0]) for q in queries]
    thresholds = [int(q[1]) for q in queries]
    hits = []
    log_lines = []
    for chrom, seq in read_fasta(genome_path):
        log_lines.append("Scanning %s (%d bp)..." % (chrom, len(seq)))
        _scan(seq, chrom, 0, pattern_sets, queries_sets, queries_raw,
              thresholds, "+", hits, limit, cancel)
        _scan(revcomp(seq), chrom, 0, pattern_sets, queries_sets, queries_raw,
              thresholds, "-", hits, limit, cancel)
        if len(hits) >= limit:
            log_lines.append("Hit limit of %d reached, stopping." % limit)
            break
    log_lines.append("Found %d sites." % len(hits))
    return hits, "\n".join(log_lines)


# --------------------------------------------------------- gtf annotation --

class GtfIndex(object):
    """Minimal GTF index: gene spans and exon intervals, per chromosome.

    Built once per file and cached, so repeated searches against the same
    genome do not re-read a 750 MB GTF.
    """

    _cache = {}

    def __init__(self, path):
        self.path = path
        self.genes = {}   # chrom -> sorted list of (start, end, name)
        self.exons = {}   # chrom -> sorted list of (start, end, name)
        self._load()

    @classmethod
    def get(cls, path):
        if not path or not os.path.isfile(path):
            return None
        key = (path, os.path.getmtime(path))
        if key not in cls._cache:
            cls._cache.clear()          # only keep one genome's index in memory
            cls._cache[key] = GtfIndex(path)
        return cls._cache[key]

    @staticmethod
    def _gene_name(attrs):
        m = re.search(r'gene_name "([^"]+)"', attrs)
        if m:
            return m.group(1)
        m = re.search(r'gene_id "([^"]+)"', attrs)
        return m.group(1) if m else "?"

    def _load(self):
        spans = {}
        with open(self.path, "r", errors="replace") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                chrom, _, feat, start, end = parts[0], parts[1], parts[2], parts[3], parts[4]
                if feat not in ("exon", "transcript", "gene"):
                    continue
                try:
                    start = int(start) - 1   # to 0-based, half open
                    end = int(end)
                except ValueError:
                    continue
                name = self._gene_name(parts[8])
                if feat == "exon":
                    self.exons.setdefault(chrom, []).append((start, end, name))
                key = (chrom, name)
                cur = spans.get(key)
                if cur is None:
                    spans[key] = [start, end]
                else:
                    if start < cur[0]:
                        cur[0] = start
                    if end > cur[1]:
                        cur[1] = end
        for (chrom, name), (start, end) in spans.items():
            self.genes.setdefault(chrom, []).append((start, end, name))
        for d in (self.genes, self.exons):
            for chrom in d:
                d[chrom].sort()

    # ---- interval lookup -------------------------------------------------
    @staticmethod
    def _overlaps(intervals, start, end):
        """Names of intervals overlapping [start, end). Linear within a
        bisect-narrowed window, which is plenty for a few thousand hits."""
        import bisect
        if not intervals:
            return []
        i = bisect.bisect_left(intervals, (start - 3000000, 0, ""))
        out = []
        for s, e, name in intervals[i:]:
            if s >= end:
                break
            if e > start:
                out.append(name)
        return out

    @staticmethod
    def _nearest(intervals, start, end):
        import bisect
        if not intervals:
            return None, None
        i = bisect.bisect_left(intervals, (start, 0, ""))
        best = (None, None)
        for j in (i - 1, i, i + 1):
            if 0 <= j < len(intervals):
                s, e, name = intervals[j]
                if e <= start:
                    d = start - e
                elif s >= end:
                    d = s - end
                else:
                    d = 0
                if best[1] is None or d < best[1]:
                    best = (name, d)
        return best

    def annotate(self, chrom, start, end):
        exon_hits = self._overlaps(self.exons.get(chrom, []), start, end)
        if exon_hits:
            return {"gene": exon_hits[0], "feature": "exonic",
                    "nearest_gene": None, "distance_bp": None}
        gene_hits = self._overlaps(self.genes.get(chrom, []), start, end)
        if gene_hits:
            return {"gene": gene_hits[0], "feature": "intronic",
                    "nearest_gene": None, "distance_bp": None}
        name, dist = self._nearest(self.genes.get(chrom, []), start, end)
        return {"gene": None, "feature": "intergenic",
                "nearest_gene": name, "distance_bp": dist}


def annotate_hits(hits, gtf_path, progress=None):
    """Add gene/feature fields to each hit, in place. Returns True if done."""
    index = GtfIndex.get(gtf_path)
    if index is None:
        return False
    for h in hits:
        info = index.annotate(h["chrom"], h["position"],
                              h["position"] + len(h["sequence"]))
        h.update(info)
    if progress:
        progress("Annotated %d sites against %s." % (hits and len(hits) or 0,
                                                     os.path.basename(gtf_path)))
    return True


# ------------------------------------------------------------- bulges -----

def bulge_variants(guide, pam, pam_side, max_dna, max_rna):
    """Expand one protospacer into the query set needed for bulge search.

    A DNA bulge is an extra base in the genome relative to the guide: the
    search window grows, and the bulged position is left as N so it matches
    anything. An RNA bulge is an extra base in the guide that is not in the
    genome: the window shrinks and that base is dropped from the query.

    Yields (spacer_length, query_without_pam, meta).
    """
    L = len(guide)
    pad = "N" * len(pam)
    out = [(L, guide, {"bulge_type": None, "bulge_size": 0,
                       "bulge_position": None, "guide": guide})]
    for k in range(1, int(max_dna) + 1):
        for i in range(1, L):          # not at the very ends
            q = guide[:i] + "N" * k + guide[i:]
            out.append((L + k, q, {"bulge_type": "DNA", "bulge_size": k,
                                   "bulge_position": i, "guide": guide}))
    for k in range(1, int(max_rna) + 1):
        for i in range(1, L - k):
            q = guide[:i] + guide[i + k:]
            out.append((L - k, q, {"bulge_type": "RNA", "bulge_size": k,
                                   "bulge_position": i, "guide": guide}))
    return out


def _anchor(h, pam_side):
    """Coordinate of the PAM end of a hit."""
    end = h["position"] + len(h["sequence"])
    if pam_side == "3":
        return end if h["strand"] == "+" else h["position"]
    return h["position"] if h["strand"] == "+" else end


def score(h, penalty=1):
    """Weighted difference count: a mismatch costs 1, a bulge `penalty` per nt."""
    return h["mismatches"] + penalty * (h.get("bulge_size") or 0)


def _compatible(ha, hb, pam_side):
    """True when two hits can be alternative alignments of one site.

    A DNA bulge grows the search window and an RNA bulge shrinks it, so
    between two bulged readings of the same site the shifts add. Neither the
    start nor the PAM can move further than the bulges account for.
    """
    reach = (ha.get("bulge_size") or 0) + (hb.get("bulge_size") or 0)
    return (abs(_anchor(ha, pam_side) - _anchor(hb, pam_side)) <= reach
            and abs(ha["position"] - hb["position"]) <= reach)


def _dedupe(hits, pam_side="3", penalty=1):
    """Collapse alternative alignments of one site, keep genuinely distinct ones.

    Hits are clustered by complete linkage: a hit joins a cluster only when it
    is a possible alternative alignment of *every* member, never merely of the
    nearest one. Single linkage would chain — a run of sites 4 bp apart, each
    within reach of the next, would weld into one cluster spanning far more
    than any bulge can explain, which is most likely exactly in the
    repeat-rich regions where a guide needs the most care.

    The member kept is the one with the lowest weighted score (a mismatch
    costs 1, a bulge `penalty` per nt), then fewest mismatches. The same score
    decides the search limits and the ranking, so the tool cannot show one
    order while having searched by another. The discarded readings are
    kept on the hit as `alternatives`, with their positions, so a merge can be
    audited afterwards.
    """
    def rank(h):
        return (score(h, penalty),
                h["mismatches"],
                1 if h.get("bulge_type") else 0,
                h.get("bulge_size") or 0)

    by_contig = {}
    for h in hits:
        by_contig.setdefault((h["chrom"], h["strand"]), []).append(h)

    out = []
    for group in by_contig.values():
        group.sort(key=lambda h: _anchor(h, pam_side))
        clusters = []
        for h in group:
            for members in clusters:
                if all(_compatible(h, m, pam_side) for m in members):
                    members.append(h)
                    break
            else:
                clusters.append([h])

        for members in clusters:
            members.sort(key=rank)
            best = members[0]
            best["alternatives"] = [
                {"bulge_type": m.get("bulge_type"),
                 "bulge_size": m.get("bulge_size") or 0,
                 "mismatches": m["mismatches"],
                 "position": m["position"]}
                for m in members[1:]]
            out.append(best)

    out.sort(key=lambda h: (score(h, penalty), h["mismatches"],
                            h["chrom"], h["position"]))
    return out


def run_search(genome_path, pam, pam_side, guides, mismatches,
               max_dna=0, max_rna=0, binary=None, device="C",
               on_start=None, progress=None, cancel=None, penalty=1):
    """Run the whole search, including bulge passes, and return merged hits.

    Each distinct window length needs its own Cas-OFFinder run, because the
    program requires every query in a run to be the same length. Since one run
    carries exactly one bulge size, the weighted budget turns straight into
    that run's mismatch limit: `mismatches` is the total budget, a bulge costs
    `penalty` per nt, and what is left is how many mismatches that pass may
    spend. A pass whose bulge already exceeds the budget is not run at all.
    """
    def say(msg):
        if progress:
            progress(msg)

    pad = "N" * len(pam)
    by_length = {}
    for guide in guides:
        for spacer_len, query, meta in bulge_variants(guide, pam, pam_side,
                                                      max_dna, max_rna):
            cost = penalty * (meta.get("bulge_size") or 0)
            if cost > mismatches:
                continue        # this bulge alone spends the whole budget
            full = query + pad if pam_side == "3" else pad + query
            by_length.setdefault(spacer_len, {})[full] = meta

    all_hits = []
    logs = []
    for n, (spacer_len, queries) in enumerate(sorted(by_length.items()), 1):
        if cancel is not None and cancel.is_set():
            raise Cancelled("Search stopped.")
        pattern = ("N" * spacer_len + pam) if pam_side == "3" else (pam + "N" * spacer_len)
        kinds = set((m["bulge_type"] or "no bulge") for m in queries.values())
        bulge_cost = penalty * max((m.get("bulge_size") or 0)
                                   for m in queries.values())
        limit = max(0, mismatches - bulge_cost)
        say("Pass %d of %d: %d nt window (%s), %d queries, up to %d mismatch%s..."
            % (n, len(by_length), spacer_len, ", ".join(sorted(kinds)),
               len(queries), limit, "" if limit == 1 else "es"))

        qlist = [(q, limit) for q in queries]
        if binary:
            hits, log = run_binary(binary, genome_path, pattern, qlist,
                                   device=device, on_start=on_start)
        else:
            hits, log = run_python(genome_path, pattern, qlist, cancel=cancel)
        logs.append(log)

        for h in hits:
            meta = queries.get(h["query"], {})
            h["bulge_type"] = meta.get("bulge_type")
            h["bulge_size"] = meta.get("bulge_size", 0)
            h["bulge_position"] = meta.get("bulge_position")
            h["guide"] = meta.get("guide", h["query"])
        all_hits.extend(hits)
        say("Pass %d found %d raw sites." % (n, len(hits)))

    merged = _dedupe(all_hits, pam_side, penalty)
    if len(by_length) > 1:
        say("Merged %d raw sites into %d distinct sites."
            % (len(all_hits), len(merged)))
    return merged, "\n".join(logs)
