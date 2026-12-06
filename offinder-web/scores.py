"""CFD and MIT off-target scores for the Cas-OFFinder web app.

Two published scores that turn a mismatch pattern into "how likely is this
site to actually be cut":

* **CFD** (Cutting Frequency Determination, Doench et al. 2016,
  Nat Biotechnol 34:184) multiplies one empirical penalty per mismatch
  (which base pairs with which, at which position along the protospacer)
  by a penalty for the PAM dinucleotide. 1.0 is a perfect match; anything
  above ~0.2 is usually treated as worth verifying.

* **MIT / Hsu** (Hsu et al. 2013, Nat Biotechnol 31:827, the score that
  crispr.mit.edu used) weights each mismatch by position, then penalises
  mismatches that sit close together and penalises the total count.
  Reported 0-100.

Both were trained on SpCas9 with a 20 nt protospacer and a 3' PAM, so they
are only computed for 3'-PAM nucleases here; for Cas12a and friends the
scores are reported as unavailable rather than as a number that means
nothing. The tables below are the published ones: the CFD mismatch and PAM
matrices from the Doench 2016 supplement, and the MIT position weight
vector. Values were checked against the reference implementations in
CRISPOR (crispor.py `calcHitScore` / `calcCfdScore`).

The per-site scores are combined into a per-guide specificity score with
the aggregate formula from crispr.mit.edu, 100 / (100 + sum of off-target
scores), so a guide whose off-targets are all implausible scores near 100.
"""

# ------------------------------------------------------------- MIT / Hsu --

# Position weights, 5' to 3' along a 20 nt protospacer ("matrix M").
MIT_WEIGHTS = [0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079,
               0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804,
               0.685, 0.583]

# ------------------------------------------------------------------- CFD --

# CFD_MISMATCH[pair][i] is the penalty for that RNA:DNA pair at position
# i+1 of the protospacer. The key is the guide (RNA, T written as U) base
# and the DNA base of the strand that pairs with it, i.e. the complement of
# the base seen in the matched site.
CFD_MISMATCH = {
    "rA:dA": [
        1.0, 0.727272727, 0.705882353, 0.636363636, 0.363636364, 0.714285714, 0.4375,
        0.428571429, 0.6, 0.882352941, 0.307692308, 0.333333333, 0.3, 0.533333333, 0.2, 0.0,
        0.133333333, 0.5, 0.538461538, 0.6
    ],
    "rA:dC": [
        1.0, 0.8, 0.611111111, 0.625, 0.72, 0.714285714, 0.705882353, 0.733333333,
        0.666666667, 0.555555556, 0.65, 0.722222222, 0.652173913, 0.466666667, 0.65,
        0.192307692, 0.176470588, 0.4, 0.375, 0.764705882
    ],
    "rA:dG": [
        0.857142857, 0.785714286, 0.428571429, 0.352941176, 0.5, 0.454545455, 0.4375,
        0.428571429, 0.571428571, 0.333333333, 0.4, 0.263157895, 0.210526316, 0.214285714,
        0.272727273, 0.0, 0.176470588, 0.19047619, 0.206896552, 0.227272727
    ],
    "rC:dA": [
        1.0, 0.909090909, 0.6875, 0.8, 0.636363636, 0.928571429, 0.8125, 0.875, 0.875,
        0.941176471, 0.307692308, 0.538461538, 0.7, 0.733333333, 0.066666667, 0.307692308,
        0.466666667, 0.642857143, 0.461538462, 0.3
    ],
    "rC:dC": [
        0.913043478, 0.695652174, 0.5, 0.5, 0.6, 0.5, 0.470588235, 0.642857143, 0.619047619,
        0.388888889, 0.25, 0.444444444, 0.136363636, 0.0, 0.05, 0.153846154, 0.058823529,
        0.133333333, 0.125, 0.058823529
    ],
    "rC:dT": [
        1.0, 0.727272727, 0.866666667, 0.842105263, 0.571428571, 0.928571429, 0.75, 0.65,
        0.857142857, 0.866666667, 0.75, 0.714285714, 0.384615385, 0.35, 0.222222222, 1.0,
        0.466666667, 0.538461538, 0.428571429, 0.5
    ],
    "rG:dA": [
        1.0, 0.636363636, 0.5, 0.363636364, 0.3, 0.666666667, 0.571428571, 0.625, 0.533333333,
        0.8125, 0.384615385, 0.384615385, 0.3, 0.266666667, 0.142857143, 0.0, 0.25,
        0.666666667, 0.666666667, 0.7
    ],
    "rG:dG": [
        0.714285714, 0.692307692, 0.384615385, 0.529411765, 0.785714286, 0.681818182, 0.6875,
        0.615384615, 0.538461538, 0.4, 0.428571429, 0.529411765, 0.421052632, 0.428571429,
        0.272727273, 0.0, 0.235294118, 0.476190476, 0.448275862, 0.428571429
    ],
    "rG:dT": [
        0.9, 0.846153846, 0.75, 0.9, 0.866666667, 1.0, 1.0, 1.0, 0.642857143, 0.933333333,
        1.0, 0.933333333, 0.923076923, 0.75, 0.941176471, 1.0, 0.933333333, 0.692307692,
        0.714285714, 0.9375
    ],
    "rU:dC": [
        0.956521739, 0.84, 0.5, 0.625, 0.64, 0.571428571, 0.588235294, 0.733333333,
        0.619047619, 0.5, 0.4, 0.5, 0.260869565, 0.0, 0.05, 0.346153846, 0.117647059,
        0.333333333, 0.25, 0.176470588
    ],
    "rU:dG": [
        0.857142857, 0.857142857, 0.428571429, 0.647058824, 1.0, 0.909090909, 0.6875, 1.0,
        0.923076923, 0.533333333, 0.666666667, 0.947368421, 0.789473684, 0.285714286,
        0.272727273, 0.666666667, 0.705882353, 0.428571429, 0.275862069, 0.090909091
    ],
    "rU:dT": [
        1.0, 0.846153846, 0.714285714, 0.476190476, 0.5, 0.866666667, 0.875, 0.8, 0.928571429,
        0.857142857, 0.75, 0.8, 0.692307692, 0.619047619, 0.578947368, 0.909090909,
        0.533333333, 0.666666667, 0.285714286, 0.5625
    ],
}

# Penalty for the PAM dinucleotide (the two bases 3' of the protospacer).
CFD_PAM = {
    "AA": 0.0,
    "AC": 0.0,
    "AG": 0.259259259,
    "AT": 0.0,
    "CA": 0.0,
    "CC": 0.0,
    "CG": 0.107142857,
    "CT": 0.0,
    "GA": 0.069444444,
    "GC": 0.022222222,
    "GG": 1.0,
    "GT": 0.016129032,
    "TA": 0.0,
    "TC": 0.0,
    "TG": 0.038961039,
    "TT": 0.0,
}

_DNA_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


# ----------------------------------------------------------- site layout --

def split_site(sequence, guide_length, pam_length, pam_side):
    """Split a matched window into (protospacer, pam).

    Cas-OFFinder returns the whole window, protospacer plus PAM, with the
    mismatched bases in lower case.
    """
    seq = (sequence or "").upper()
    if guide_length <= 0 or pam_length < 0 or len(seq) < guide_length + pam_length:
        return None, None
    if str(pam_side) == "5":
        return seq[pam_length:pam_length + guide_length], seq[:pam_length]
    return seq[:guide_length], seq[guide_length:guide_length + pam_length]


def _acgt(seq):
    return bool(seq) and all(c in "ACGT" for c in seq)


# -------------------------------------------------------------- MIT score --

def mit_score(guide, site):
    """MIT/Hsu score for one site, 0-100, or None if it cannot be computed.

    Follows the three-part formula from crispr.mit.edu: the product of the
    position weights of the mismatched bases, a penalty for mismatches that
    cluster together, and a 1/n^2 penalty on the mismatch count.
    """
    guide = (guide or "").upper()
    site = (site or "").upper()
    if not _acgt(guide) or not _acgt(site) or len(guide) != len(site):
        return None

    start, max_dist = 0, 19
    if len(guide) > 20:
        # longer protospacers (NmCas9 and such): score the 20 nt next to the PAM
        guide, site = guide[-20:], site[-20:]
    elif len(guide) == 20:
        pass
    elif len(guide) == 19:
        # the first position carries no weight, so padding it is harmless
        guide, site = "A" + guide, "A" + site
    elif len(guide) >= 15:
        start = 20 - len(guide)
        max_dist = len(guide) - 1
    else:
        return None

    dists, last, count = [], None, 0
    weighted = 1.0
    for pos in range(start, len(guide)):
        if guide[pos] != site[pos]:
            count += 1
            if last is not None:
                dists.append(pos - last)
            weighted *= 1.0 - MIT_WEIGHTS[pos]
            last = pos

    if count == 0:
        return 100.0
    if count < 2:
        spread = 1.0
    else:
        avg = sum(dists) / float(len(dists))
        spread = 1.0 / (((max_dist - avg) / float(max_dist)) * 4 + 1)
    return weighted * spread * (1.0 / (count ** 2)) * 100


# -------------------------------------------------------------- CFD score --

def cfd_score(guide, site, pam):
    """CFD score for one site, 0-1, or None if it cannot be computed.

    ``guide`` and ``site`` are protospacers of the same length; ``pam`` is
    the matched PAM, of which the last two bases are used.
    """
    guide = (guide or "").upper()
    site = (site or "").upper()
    pam = (pam or "").upper()
    if not _acgt(guide) or not _acgt(site) or len(guide) != len(site):
        return None
    if len(guide) > 20:
        guide, site = guide[-20:], site[-20:]
    elif len(guide) != 20:
        # the matrix is defined for 20 nt only
        return None
    if len(pam) < 2 or not _acgt(pam[-2:]):
        return None

    score = CFD_PAM[pam[-2:]]
    for i, (g, s) in enumerate(zip(guide, site)):
        if g == s:
            continue
        key = "r%s:d%s" % ("U" if g == "T" else g, _DNA_COMPLEMENT[s])
        row = CFD_MISMATCH.get(key)
        if row is None:
            return None
        score *= row[i]
    return score


# ------------------------------------------------- per-guide specificity --

def guide_specificity(hit_scores):
    """Aggregate per-site scores (0-100) into a guide specificity, 0-100.

    The crispr.mit.edu formula: 100 / (100 + sum of the off-target scores),
    as a percentage. A guide with no plausible off-target scores close to
    100, and a guide with one perfect-looking off-target scores 50.

    The trailing * 100 is the part that is easy to drop: without it the
    fraction looks like a plausible score, but every guide lands between 0
    and 1 and the colour thresholds below call them all terrible.
    """
    total = sum(s for s in hit_scores if s is not None)
    return 100.0 * (100.0 / (100.0 + total))


# ------------------------------------------------------------- the driver --

def score_hits(hits, guide_length, pam, pam_side):
    """Add ``cfd`` and ``mit`` to every hit, in place.

    Returns a summary dict: whether the scores apply at all, why not if
    they don't, and the per-guide specificity scores.

    Bulged sites are left unscored on purpose. Both scores are a product of
    one penalty per protospacer position, which only means something when
    the guide and the site line up base for base; neither paper fits a term
    for an inserted or deleted base, so a bulged site gets no number rather
    than a made-up one.
    """
    pam = (pam or "").upper()
    pam_len = len(pam)
    summary = {"applicable": True, "reason": None, "guides": {},
               "unscored_bulges": 0}

    if str(pam_side) != "3":
        summary["applicable"] = False
        summary["reason"] = ("CFD and MIT scores are calibrated for SpCas9 with a 3' PAM, "
                             "so they are not shown for a 5'-PAM nuclease.")
    elif guide_length < 15:
        summary["applicable"] = False
        summary["reason"] = ("CFD and MIT scores need a protospacer of at least 15 nt "
                             "(CFD needs exactly 20).")

    if not summary["applicable"]:
        for h in hits:
            h["cfd"] = None
            h["mit"] = None
        return summary

    per_guide = {}
    for h in hits:
        # the unpadded protospacer the hit came from; `query` carries the
        # PAM padding, and an N wherever a DNA bulge was allowed
        guide = (h.get("guide") or "").upper()
        if not guide:
            g_spacer, _ = split_site(h.get("query"), guide_length, pam_len, pam_side)
            guide = g_spacer or ""
        o_spacer, o_pam = split_site(h.get("sequence"), len(guide), pam_len, pam_side)

        cfd = mit = None
        if h.get("bulge_type"):
            summary["unscored_bulges"] += 1
        elif guide and o_spacer:
            cfd = cfd_score(guide, o_spacer, o_pam)
            mit = mit_score(guide, o_spacer)
        h["cfd"] = None if cfd is None else round(cfd, 6)
        h["mit"] = None if mit is None else round(mit, 4)

        bucket = per_guide.setdefault(guide or h.get("query"),
                                      {"mit": [], "cfd": [], "n": 0})
        # the on-target is not its own off-target; a bulged site with no
        # mismatch still is one
        if h.get("mismatches", 0) > 0 or h.get("bulge_type"):
            bucket["n"] += 1
            if mit is not None:
                bucket["mit"].append(mit)
            if cfd is not None:
                bucket["cfd"].append(cfd * 100.0)

    for query, b in per_guide.items():
        summary["guides"][query] = {
            "offtargets": b["n"],
            "mit_specificity": round(guide_specificity(b["mit"]), 2) if b["mit"] else None,
            "cfd_specificity": round(guide_specificity(b["cfd"]), 2) if b["cfd"] else None,
            "max_cfd": round(max(b["cfd"]) / 100.0, 6) if b["cfd"] else None,
            "cfd_above_02": sum(1 for s in b["cfd"] if s >= 20.0) if b["cfd"] else 0,
        }
    return summary
