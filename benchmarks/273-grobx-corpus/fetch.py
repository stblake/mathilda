#!/usr/bin/env python3
"""Experiment 273: fetch grobx's benchmark corpus and build the manifest.

    python3 fetch.py            # download (if absent), verify, unpack, manifest
    python3 fetch.py --refresh  # download grobx.json again (the site updates it)

What it writes, all under data/:

  grobx.json          the per-instance timings behind grobx.com/benchmarks.html,
                      as published (tracked, for provenance)
  grobx-corpus.zip    grobx.com/download.html's "grobx-corpus.zip": every
                      instance the benchmarks show, in msolve's input format
                      (not tracked: 16.6 MB; its sha256 is in SHA256SUMS)
  corpus/             the zip, unpacked (not tracked)
  instances.json      the manifest (tracked): one entry per (instance, field)
                      that grobx.json lists -- 571 of them -- with its file,
                      family, corpus set, characteristic, size, and the
                      published time of every program at 1 and 8 threads

A checksum that differs from SHA256SUMS is reported, not fatal: grobx.com
re-publishes both files as the corpus grows, and the manifest is then rebuilt
from what was downloaded.  The tracked copies are the ones the README's
numbers refer to.
"""
import argparse
import hashlib
import json
import os
import re
import sys
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
URLS = {"grobx.json": "https://grobx.com/grobx.json",
        "grobx-corpus.zip": "https://grobx.com/grobx-corpus.zip"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(name, force):
    path = os.path.join(DATA, name)
    if os.path.exists(path) and not force:
        return path
    print("downloading", URLS[name], file=sys.stderr)
    req = urllib.request.Request(URLS[name], headers={"User-Agent": "groebner-bench"})
    with urllib.request.urlopen(req) as r, open(path + ".part", "wb") as fh:
        fh.write(r.read())
    os.replace(path + ".part", path)
    return path


def check_sums():
    sums = {}
    fn = os.path.join(DATA, "SHA256SUMS")
    if os.path.exists(fn):
        for line in open(fn):
            if line.strip():
                h, name = line.split()
                sums[name] = h
    for name in URLS:
        path = os.path.join(DATA, name)
        got = sha256(path)
        if name in sums and sums[name] != got:
            print("WARNING: %s sha256 %s differs from SHA256SUMS (%s): grobx.com "
                  "has re-published it" % (name, got, sums[name]), file=sys.stderr)


def unpack(zpath):
    dest = os.path.join(DATA, "corpus")
    if os.path.isdir(os.path.join(dest, "grobx-corpus")):
        return os.path.join(dest, "grobx-corpus")
    with zipfile.ZipFile(zpath) as z:
        for m in z.namelist():           # refuse anything that escapes dest
            if m.startswith("/") or ".." in m.split("/"):
                raise SystemExit("unsafe path in zip: %r" % m)
        z.extractall(dest)
    return os.path.join(dest, "grobx-corpus")


def published(rows):
    """{(instance, prime): {program: {threads: {...}}}} -- each program's most
    recent version only (grobx.json keeps older grobx versions too)."""
    def vkey(v):
        return [int(x) if x.isdigit() else x for x in re.split(r"[.\-p]", v)]
    latest = {}
    for r in rows:
        k = r["program"]
        if k not in latest or vkey(r["version"]) > vkey(latest[k]):
            latest[k] = r["version"]
    out = {}
    for r in rows:
        key = (r["instance"], r["prime"])
        ent = {"version": r["version"], "trials": r["trials"]}
        if r["seconds"] is not None:
            ent["seconds"] = round(r["seconds"], 6)
        for f in ("timeout", "stopped", "error"):
            if r[f]:
                ent[f] = r[f]
        if r["timeout_s"]:
            ent["timeout_s"] = r["timeout_s"]
        if r["oom_s"]:
            ent["oom_s"] = r["oom_s"]
        if r["reason"]:
            ent["reason"] = r["reason"]
        if r["wrong"]:
            ent["wrong"] = r["wrong"]
        prog = r["program"] if r["version"] == latest[r["program"]] \
            else "%s %s" % (r["program"], r["version"])
        out.setdefault(key, {}).setdefault(prog, {})[str(r["params"].get("threads"))] = ent
    return out


def manifest(corpus):
    d = json.load(open(os.path.join(DATA, "grobx.json")))
    rows = [dict(zip(d["columns"], r)) for r in d["rows"]]
    files = {}
    for root, _, fs in os.walk(corpus):
        for f in fs:
            m = re.match(r"(.*)-p(\d+)\.ms$", f)
            if m:
                files[(m.group(1), int(m.group(2)))] = os.path.relpath(os.path.join(root, f), corpus)
    pub = published(rows)
    meta = {}
    for r in rows:
        meta[(r["instance"], r["prime"])] = (r["family"], r["set"])
    out = []
    for (inst, p), (fam, cset) in sorted(meta.items(), key=lambda kv: (kv[1][1], kv[1][0], kv[0])):
        rel = files.get((inst, p))
        e = {"id": "%s-p%d" % (inst, p), "instance": inst, "family": fam, "set": cset,
             "prime": p, "order": "grevlex", "file": rel,
             "classic": fam in d.get("classic", [])}
        if rel is None:
            e["missing"] = True
        else:
            path = os.path.join(corpus, rel)
            with open(path) as fh:
                head = fh.readline()
                char = fh.readline()
                body = fh.read()
            e["nvars"] = len(head.strip().split(","))
            e["npolys"] = body.count(",") + 1
            e["bytes"] = os.path.getsize(path)
            e["sha256"] = sha256(path)
            if int(char.strip()) != p:
                e["char_mismatch"] = int(char.strip())
        e["published"] = pub.get((inst, p), {})
        out.append(e)
    used = {(e["instance"], e["prime"]) for e in out}
    unlisted = sorted(v for k, v in files.items() if k not in used)
    with open(os.path.join(DATA, "instances.json"), "w") as fh:
        json.dump({"source": "https://grobx.com/grobx.json + https://grobx.com/grobx-corpus.zip",
                   "wrongs": d.get("wrongs", {}), "classic": d.get("classic", []),
                   "unlisted_files": unlisted, "instances": out}, fh, indent=1)
        fh.write("\n")
    print("%d instances, %d without a file, %d corpus files not on the benchmarks page"
          % (len(out), sum(1 for e in out if e.get("missing")), len(unlisted)), file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh", action="store_true", help="download grobx.json again")
    ap.add_argument("--refresh-corpus", action="store_true", help="download the zip again")
    a = ap.parse_args()
    os.makedirs(DATA, exist_ok=True)
    download("grobx.json", a.refresh)
    z = download("grobx-corpus.zip", a.refresh_corpus)
    check_sums()
    if a.refresh_corpus and os.path.isdir(os.path.join(DATA, "corpus")):
        import shutil
        shutil.rmtree(os.path.join(DATA, "corpus"))
    manifest(unpack(z))


if __name__ == "__main__":
    main()
