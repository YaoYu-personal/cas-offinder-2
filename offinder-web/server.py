#!/usr/bin/env python3
"""Local web app for Cas-OFFinder 2.4.

Standard library only -- no pip install needed. Start it with:

    python server.py

then open http://127.0.0.1:8765 in a browser.
"""

import atexit
import json
import os
import signal
import socketserver
import sys
import threading
import traceback
import uuid
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import engine  # noqa: E402
import scores  # noqa: E402

GENOMES_PATH = os.path.join(HERE, "genomes.json")

# Shown in the page header, so you can tell at a glance whether the browser
# is showing a cached copy of an older build.
APP_VERSION = "1.2 · CFD + MIT scores"

DEFAULT_GENOMES = [
    {"id": "hg38", "name": "Human (GRCh38/hg38)", "species": "human", "path": "", "gtf": ""},
    {"id": "mm39", "name": "Mouse (GRCm39/mm39)", "species": "mouse", "path": "", "gtf": ""},
]

# jobs: id -> {state, log, hits, error, params}
JOBS = {}
JOBS_LOCK = threading.Lock()


def load_genomes():
    if os.path.isfile(GENOMES_PATH):
        try:
            with open(GENOMES_PATH) as fh:
                data = json.load(fh)
            if isinstance(data, list) and data:
                return data
        except Exception:
            pass
    return list(DEFAULT_GENOMES)


def save_genomes(genomes):
    with open(GENOMES_PATH, "w") as fh:
        json.dump(genomes, fh, indent=2)


def genome_status(g):
    path = g.get("path") or ""
    out = dict(g)
    out["exists"] = bool(path) and os.path.exists(path)
    out["kind"] = None
    if out["exists"]:
        if os.path.isdir(path):
            try:
                names = os.listdir(path)
            except OSError:
                names = []
            fa = [n for n in names if n.lower().endswith((".fa", ".fasta", ".fna"))]
            tb = [n for n in names if n.lower().endswith(".2bit")]
            out["kind"] = "directory"
            out["file_count"] = len(fa) + len(tb)
        else:
            out["kind"] = "2bit" if path.lower().endswith(".2bit") else "fasta"
            out["file_count"] = 1
    gtf = g.get("gtf") or ""
    out["gtf"] = gtf
    out["gtf_exists"] = bool(gtf) and os.path.isfile(gtf)
    return out


def run_job(job_id, params):
    def log(msg):
        with JOBS_LOCK:
            JOBS[job_id]["log"].append(msg)

    try:
        genome_path = params["genome_path"]
        pattern = params["pattern"]
        queries = [(q["sequence"], q["mismatches"]) for q in params["queries"]]
        backend = params.get("backend", "auto")
        device = params.get("device", "C")
        max_dna = int(params.get("dna_bulge") or 0)
        max_rna = int(params.get("rna_bulge") or 0)
        pen = params.get("bulge_penalty")
        penalty = 1 if pen is None else int(pen)

        binary = engine.find_binary(params.get("binary") or None)
        use_binary = backend == "binary" or (backend == "auto" and binary)

        if use_binary and not binary:
            raise RuntimeError(
                "No cas-offinder executable found. Build it from the source in "
                "the parent folder, or set the path in the Settings panel.")

        def register(proc):
            with JOBS_LOCK:
                JOBS[job_id]["proc"] = proc

        with JOBS_LOCK:
            cancel = JOBS[job_id]["cancel"]

        if use_binary:
            log("Running %s on device %s..." % (binary, device))
        else:
            log("No binary available -- using the built-in Python search "
                "(small genomes only, this is slow on hg38/mm39).")

        pam = params["pam"]
        side = params.get("pam_side", "3")
        guides = params.get("guides") or []
        if not guides:
            # derive the protospacers from the padded queries
            guides = [q["sequence"][:-len(pam)] if side == "3"
                      else q["sequence"][len(pam):] for q in params["queries"]]

        hits, out_log = engine.run_search(
            genome_path, pam, side, guides,
            params["queries"][0]["mismatches"] if params["queries"] else 0,
            max_dna=max_dna, max_rna=max_rna,
            binary=binary if use_binary else None, device=device,
            on_start=register, progress=log, cancel=cancel, penalty=penalty)

        for line in out_log.splitlines():
            line = line.strip()
            # the binary prints a line per genome chunk; it is pure noise and
            # it used to push the pass headers out of the visible log
            if not line or "in chunk #" in line:
                continue
            log(line)

        gtf = params.get("gtf") or ""
        if gtf and hits:
            log("Annotating %d sites against %s (first run on a large GTF "
                "takes a minute)..." % (len(hits), os.path.basename(gtf)))
            try:
                if engine.annotate_hits(hits, gtf):
                    log("Annotation done.")
                else:
                    log("Annotation skipped: GTF not readable at %s" % gtf)
            except Exception as exc:
                log("Annotation failed (%s) -- results are still valid." % exc)

        score_summary = None
        if hits:
            guide_length = params.get("guide_length") or (
                len(guides[0]) if guides else 0)
            try:
                score_summary = scores.score_hits(hits, guide_length, pam, side)
                if score_summary.get("applicable"):
                    bulges = score_summary.get("unscored_bulges") or 0
                    log("Scored %d sites (CFD and MIT)%s."
                        % (len(hits) - bulges,
                           ", %d bulged sites left unscored" % bulges if bulges else ""))
                else:
                    log("Scoring skipped: %s" % score_summary.get("reason"))
            except Exception as exc:
                log("Scoring failed (%s) -- results are still valid." % exc)

        with JOBS_LOCK:
            JOBS[job_id]["hits"] = hits
            JOBS[job_id]["scores"] = score_summary
            JOBS[job_id]["state"] = "done"
        log("Done: %d sites." % len(hits))
    except engine.Cancelled:
        with JOBS_LOCK:
            JOBS[job_id]["state"] = "stopped"
            JOBS[job_id]["log"].append("Search stopped.")
    except Exception as exc:
        with JOBS_LOCK:
            if JOBS.get(job_id, {}).get("stopping"):
                JOBS[job_id]["state"] = "stopped"
                JOBS[job_id]["log"].append("Search stopped.")
                return
            JOBS[job_id]["state"] = "error"
            JOBS[job_id]["error"] = str(exc)
            JOBS[job_id]["log"].append("ERROR: %s" % exc)
        if not isinstance(exc, RuntimeError):
            # a RuntimeError here is an expected, reported condition (bad
            # device, bad input); anything else is worth a traceback
            traceback.print_exc()


class Handler(BaseHTTPRequestHandler):
    server_version = "CasOffinderWeb/1.0"

    def log_message(self, fmt, *args):
        sys.stderr.write("%s - %s\n" % (self.address_string(), fmt % args))

    # ------------------------------------------------------------ helpers --
    def _send_json(self, obj, status=200):
        body = json.dumps(obj).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store, max-age=0")
        self.end_headers()
        self.wfile.write(body)

    def _send_file(self, path, content_type):
        try:
            with open(path, "rb") as fh:
                body = fh.read()
        except OSError:
            self.send_error(404)
            return
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        # the page is read from disk on every request, so an edit to
        # index.html shows up on a plain reload rather than needing Ctrl+F5
        self.send_header("Cache-Control", "no-store, max-age=0")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _read_json(self):
        length = int(self.headers.get("Content-Length") or 0)
        if not length:
            return {}
        return json.loads(self.rfile.read(length).decode("utf-8"))

    # ----------------------------------------------------------------- GET --
    def do_GET(self):
        path = self.path.split("?")[0]
        if path in ("/", "/index.html"):
            self._send_file(os.path.join(HERE, "index.html"), "text/html; charset=utf-8")
            return
        if path == "/api/config":
            binary = engine.find_binary()
            info = {"binary": binary, "version": None, "devices": [],
                    "app_version": APP_VERSION}
            if binary:
                probe = engine.list_devices(binary)
                if probe.get("ok"):
                    info["version"] = probe.get("version")
                    info["devices"] = probe.get("devices", [])
            info["genomes"] = [genome_status(g) for g in load_genomes()]
            self._send_json(info)
            return
        if path.startswith("/api/job/"):
            job_id = path.rsplit("/", 1)[-1]
            with JOBS_LOCK:
                job = JOBS.get(job_id)
                if not job:
                    self._send_json({"error": "unknown job"}, 404)
                    return
                self._send_json({
                    "state": job["state"],
                    "log": job["log"][-200:],
                    "error": job.get("error"),
                    "hits": job.get("hits") if job["state"] == "done" else None,
                    "scores": job.get("scores") if job["state"] == "done" else None,
                    "params": job.get("params"),
                })
            return
        self.send_error(404)

    # ---------------------------------------------------------------- POST --
    def do_POST(self):
        path = self.path.split("?")[0]
        try:
            data = self._read_json()
        except Exception as exc:
            self._send_json({"error": "bad JSON: %s" % exc}, 400)
            return

        if path == "/api/genomes":
            genomes = data.get("genomes") or []
            save_genomes(genomes)
            self._send_json({"genomes": [genome_status(g) for g in genomes]})
            return

        if path.startswith("/api/stop/"):
            job_id = path.rsplit("/", 1)[-1]
            with JOBS_LOCK:
                job = JOBS.get(job_id)
                if not job:
                    self._send_json({"error": "unknown job"}, 404)
                    return
                if job["state"] != "running":
                    self._send_json({"state": job["state"]})
                    return
                job["stopping"] = True
                job["cancel"].set()
                proc = job.get("proc")
                job["log"].append("Stopping...")
            engine.kill_process(proc)
            self._send_json({"state": "stopping"})
            return

        if path == "/api/run":
            problems = []
            pattern = (data.get("pattern") or "").upper()
            if not engine.valid_pattern(pattern):
                problems.append("The pattern contains characters that are not IUPAC codes.")
            queries = data.get("queries") or []
            if not queries:
                problems.append("No guide sequences given.")
            for q in queries:
                seq = (q.get("sequence") or "").upper()
                if not engine.valid_pattern(seq):
                    problems.append("Query %s is not a valid IUPAC sequence." % seq)
                elif len(seq) != len(pattern):
                    problems.append(
                        "Query %s is %d bases but the pattern is %d."
                        % (seq, len(seq), len(pattern)))
            genome_path = data.get("genome_path") or ""
            if not genome_path:
                problems.append("No genome selected.")
            elif not os.path.exists(genome_path):
                problems.append("Genome path does not exist: %s" % genome_path)
            if problems:
                self._send_json({"error": " ".join(problems)}, 400)
                return

            job_id = uuid.uuid4().hex[:12]
            params = {
                "genome_path": genome_path,
                "pattern": pattern,
                "queries": [{"sequence": (q.get("sequence") or "").upper(),
                             "mismatches": int(q.get("mismatches") or 0)}
                            for q in queries],
                "device": data.get("device") or "C",
                "backend": data.get("backend") or "auto",
                "binary": data.get("binary") or None,
                "guide_length": int(data.get("guide_length") or 0),
                "pam": data.get("pam") or "",
                "pam_side": data.get("pam_side") or "3",
                "gtf": data.get("gtf") or "",
                "guides": [g.upper() for g in (data.get("guides") or [])],
                "bulge_penalty": (1 if data.get("bulge_penalty") is None
                                  else int(data.get("bulge_penalty"))),
                "dna_bulge": int(data.get("dna_bulge") or 0),
                "rna_bulge": int(data.get("rna_bulge") or 0),
            }
            with JOBS_LOCK:
                JOBS[job_id] = {"state": "running", "log": [], "params": params,
                                "proc": None, "stopping": False,
                                "cancel": threading.Event()}
            threading.Thread(target=run_job, args=(job_id, params), daemon=True).start()
            self._send_json({"job": job_id})
            return

        self.send_error(404)


def stop_all_jobs(*_args):
    with JOBS_LOCK:
        jobs = list(JOBS.values())
    for job in jobs:
        if job.get("state") == "running":
            job["stopping"] = True
            cancel = job.get("cancel")
            if cancel:
                cancel.set()
            engine.kill_process(job.get("proc"))


def main():
    port = int(os.environ.get("PORT", "8765"))
    if not os.path.isfile(GENOMES_PATH):
        save_genomes(DEFAULT_GENOMES)
    httpd = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    atexit.register(stop_all_jobs)
    for sig in (signal.SIGTERM, signal.SIGINT):
        try:
            signal.signal(sig, lambda *a: (stop_all_jobs(), sys.exit(0)))
        except (ValueError, OSError):
            pass
    url = "http://127.0.0.1:%d/" % port
    sys.stderr.write("Cas-OFFinder web app running at %s\n" % url)
    sys.stderr.write("Press Ctrl+C to stop.\n")
    try:
        if "--no-browser" not in sys.argv:
            threading.Timer(0.8, lambda: webbrowser.open(url)).start()
        httpd.serve_forever()
    except KeyboardInterrupt:
        stop_all_jobs()
        sys.stderr.write("\nStopped.\n")


if __name__ == "__main__":
    main()
