"""Retrieve only the five existing guest jobs. No submissions or credentials."""

import argparse
import gzip
import html
import http.cookiejar
import re
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urljoin, urlsplit
from urllib.request import HTTPCookieProcessor, build_opener

import numpy as np
from compare_pockets import ctr, data, fit, getca, pos, read_pockets, write, xyz
from prepare_pockets import RESULTS, ROOT
from scipy.spatial import cKDTree

JOBS = {"1T4B": 191489, "2BZ1": 191490, "2BZ0": 191491, "1T4D": 191492, "1GL3": 191493}
url = "https://ftmap.bu.edu/"
folder = ROOT / "data" / "raw" / "ftmap"


def text(s):
    return " ".join(html.unescape(re.sub("<[^>]+>", " ", s)).split())


def parse(body):
    # Per consensus site, preserve the number of probe clusters in the FTMap header.
    ca = {}
    sites = {}
    current = None
    for line in body.splitlines():
        if line.startswith("HEADER"):
            m = re.search(r"crosscluster\.(\d+)\.(\d+)", line, re.I)
            current = tuple(map(int, m.groups())) if m else None
            if current:
                sites[current] = []
        if line.startswith(("ATOM  ", "HETATM")):
            if current is None:
                if line[12:16].strip() == "CA" and line[21] in "AB":
                    ca[pos(line)] = xyz(line)
            elif not line[12:16].strip().lstrip("0123456789").startswith("H"):
                sites[current].append(xyz(line))
    if not sites or not ca:
        raise ValueError("Check format and chain IDs in the downloaded PDB")
    return ca, sites


def summarize(pid, body):
    ca, sites = parse(body)
    ref = getca(pid)
    if {x[0] for x in ca} != set("AB"):
        raise ValueError(pid + " missing a chain in FTMap result")
    r, t, rms, n = fit(ca, ref)
    if rms > 2.0 or n < 0.90 * len(ref):
        raise ValueError(pid + " check chain mapping before interpreting FTMap")
    pp = read_pockets(pid)
    model = data(pid)
    trees = {ch: cKDTree([xyz(line) for line in model if line[21] == ch]) for ch in "AB"}
    out = []
    for (rank, count), points in sites.items():
        if not points:
            continue
        pts = np.array(points) @ r + t
        c = pts.mean(axis=0)
        near = {ch: trees[ch].query(pts)[0] for ch in "AB"}
        ds = np.linalg.norm(np.stack([ctr(p) for p in pp]) - c, axis=1)
        best = pp[np.argmin(ds)]
        out.append(
            dict(
                pdb=pid,
                job=JOBS[pid],
                consensus_site=rank,
                probe_clusters=count,
                heavy_atoms=len(pts),
                x=round(c[0], 3),
                y=round(c[1], 3),
                z=round(c[2], 3),
                matched_CA=n,
                rmsd_A=round(rms, 3),
                closest_A_A=round(near["A"].min(), 2),
                closest_B_A=round(near["B"].min(), 2),
                nearest_P2Rank=best["rank"],
                centroid_distance_A=round(ds.min(), 2),
                ranks_within_5A=" ".join(p["rank"] for p, d in zip(pp, ds) if d <= 5),
            )
        )
    return out


def retrieve(output_dir):
    op = build_opener(HTTPCookieProcessor(http.cookiejar.CookieJar()))

    def get(link):
        full = urljoin(url, link)
        if urlsplit(full).netloc != "ftmap.bu.edu" or urlsplit(full).scheme != "https":
            raise ValueError(full)
        with op.open(full, timeout=30) as s:
            return s.read()

    page = get("nousername.php").decode("utf8", "replace")
    if "jobsform" not in page:
        raise RuntimeError("FTMap guest access unavailable")
    if "cluster issue" in text(re.sub(r"(?s)<!--.*?-->", "", page)):
        print("FTMap has posted a computing cluster issue.")
    recs = []
    for pid, job in JOBS.items():
        link = url + "jobdetail.php?job=" + str(job)
        raw = get(link).decode("utf8", "replace")
        if str(job) not in text(raw):
            raise RuntimeError("Cannot verify job ID " + str(job))
        fields = [text(j) for j in re.findall(r"(?is)<tr\b[^>]*>.*?</tr>", raw)]

        def val(key):
            return next((x[len(key) :].strip(" :") for x in fields if x.startswith(key)), "")

        state = val("Status")
        links = [
            (html.unescape(x), text(t))
            for x, t in re.findall(
                r'(?is)<a\s[^>]*?href=["\x27]([^"\x27]+)["\x27][^>]*>(.*?)</a>', raw
            )
        ]
        dl = [
            x
            for x, t in links
            if "file.php?" in x
            and ("pdb" in t.lower() or "pdb" in x.lower())
            and "prot_file" not in x
            and "input" not in x
            and "mask" not in x
        ]
        print(pid, job, state, val("Errors"), val("Chains"), dl, flush=True)
        if not state and not dl:
            raise RuntimeError("Job status unrecognized " + link)
        recs.append(
            dict(
                Job=job,
                PDB=pid,
                Status=state,
                Submitted=val("Submitted"),
                Errors=val("Errors"),
                Chains=val("Chains"),
                Link=link,
                Checked=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%SZ"),
            )
        )
        dest = folder / (pid + ".pdb")
        if dest.exists():
            continue
        for x in dl:
            content = get(x)
            if content.startswith(b"\x1f\x8b"):
                content = gzip.decompress(content)
            if b"HEADER crosscluster." not in content:
                continue
            folder.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(content)
            break
    write(output_dir / "ftmap-status.csv", recs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=RESULTS)
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Read cached PDB files only and preserve the saved job status.",
    )
    args = parser.parse_args()
    if not args.offline:
        retrieve(args.output_dir)
    rows = []
    for pid in JOBS:
        p = folder / (pid + ".pdb")
        if p.is_file():
            rows.extend(summarize(pid, p.read_text(encoding="ascii", errors="replace")))
    if rows:
        write(args.output_dir / "ftmap-sites.csv", rows)
    print(len(rows), "FTMap consensus sites available.")
