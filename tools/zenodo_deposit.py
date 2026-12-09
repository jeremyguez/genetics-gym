"""Deposit the open part of a GeneticsGym data version on Zenodo (maintainers).

Creates a draft (or a new version of a published record, or updates a draft), uploads the files and sets the
metadata: CC BY 4.0, files under embargo, reserved DOI. Nothing is public until --publish; once published the
files cannot change (the metadata, embargo date included, can).
Token: ZENODO_TOKEN, or ~/.config/zenodo/token, with scopes deposit:write and deposit:actions.

    python tools/zenodo_deposit.py --version 2026.10.2 --embargo 2027-06-30 \\
        ggym-2026.10.2-core.tar ggym-2026.10.2-core.tar.sha256 ggym-2026.10.2-full.tar \\
        ggym-2026.10.2-full.tar.sha256 LICENSES.md
"""

import argparse
import os
import sys
from pathlib import Path

import requests

DESCRIPTION = """<p>Open part of the GeneticsGym data bundles, read by the <code>ggym</code> tool
(<a href="https://pypi.org/project/ggym/">PyPI: ggym</a>): labelled variants of the benchmarks, predictor
scores, gnomAD observed counts, mutation rates and residue features for every possible missense variant (GRCh38).</p>
<p>CADD, M-CAP, PrimateAI-3D, REVEL, FoldX and PhosphoSitePlus values are not included: their licenses do not allow
open redistribution. The expected counts are not included: they will be released with a later version of gnomAD;
until then the analyses that read them (gnomAD depletion, de novo observed / expected, <code>ggym explain</code>,
<code>ggym chives train</code>) cannot be run from this deposit alone. Each source keeps its own license and
citation: see LICENSES.md.</p>
<p><code>chives-released-&lt;version&gt;.parquet</code>, when present: scores of the released CHIVES model (predicted
observed / expected ratio, lower is more constrained) for every (variant, gene) row of the bundle; this model is
CHIVES trained without CADD, M-CAP, PrimateAI-3D, REVEL and FoldX.</p>
<p>Install with <code>ggym data download</code> (core bundle) or <code>ggym data download --bundle full</code>.</p>"""


def token() -> str:
    if os.environ.get("ZENODO_TOKEN"):
        return os.environ["ZENODO_TOKEN"]
    path = Path.home() / ".config" / "zenodo" / "token"
    if path.exists():
        return path.read_text().strip()
    sys.exit("set ZENODO_TOKEN or write the token to ~/.config/zenodo/token")


def ok(r: requests.Response) -> dict:
    if r.status_code >= 400:
        sys.exit(f"{r.status_code} {r.request.method} {r.url}\n{r.text}")
    return r.json() if r.content else {}


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("files", nargs="*", help="archives, their .sha256 and LICENSES.md")
    p.add_argument("--version", required=True, help="data version, e.g. 2026.10.2")
    p.add_argument("--embargo", required=True, help="YYYY-MM-DD: files stay closed until this date")
    p.add_argument("--draft", help="id of an existing draft to update")
    p.add_argument("--new-version-of", help="id of the published record of the previous version")
    p.add_argument("--sandbox", action="store_true", help="use sandbox.zenodo.org (tests, its own token)")
    p.add_argument("--publish", action="store_true", help="publish (permanent); default: leave a draft")
    args = p.parse_args()

    api = "https://sandbox.zenodo.org/api" if args.sandbox else "https://zenodo.org/api"
    s = requests.Session()
    s.headers["Authorization"] = f"Bearer {token()}"

    if args.draft:
        dep = ok(s.get(f"{api}/deposit/depositions/{args.draft}"))
    elif args.new_version_of:
        old = ok(s.post(f"{api}/deposit/depositions/{args.new_version_of}/actions/newversion"))
        dep = ok(s.get(old["links"]["latest_draft"]))
        for f in dep.get("files", []):
            ok(s.delete(f["links"]["self"]))
    else:
        dep = ok(s.post(f"{api}/deposit/depositions", json={}))

    present = {f["filename"]: f for f in dep.get("files", [])}
    for path in map(Path, args.files):
        if path.name in present:
            ok(s.delete(present[path.name]["links"]["self"]))
        with open(path, "rb") as fh:
            ok(s.put(f"{dep['links']['bucket']}/{path.name}", data=fh))
        print(f"uploaded {path.name} ({path.stat().st_size / 1e9:.2f} GB)")

    meta = {"metadata": {
        "title": f"GeneticsGym data bundle {args.version} (open part)",
        "upload_type": "dataset",
        "description": DESCRIPTION,
        "creators": [{"name": "Guez, Jeremy", "affiliation": "Broad Institute of MIT and Harvard"}],
        "version": args.version,
        "license": "cc-by-4.0",
        "access_right": "embargoed",
        "embargo_date": args.embargo,
        "prereserve_doi": True,
        "keywords": ["variant effect prediction", "missense", "benchmark", "human genetics"],
        "related_identifiers": [{"identifier": "https://github.com/jeremyguez/genetics-gym",
                                 "relation": "isSupplementTo", "resource_type": "software"}],
    }}
    dep = ok(s.put(dep["links"]["self"], json=meta))
    doi = dep["metadata"]["prereserve_doi"]["doi"]
    site = api.removesuffix("/api")
    if args.publish:
        dep = ok(s.post(dep["links"]["publish"]))
        print(f"published: {site}/records/{dep['record_id']} (DOI {doi})")
    else:
        print(f"draft {dep['id']}, not published: {site}/uploads/{dep['id']} (reserved DOI {doi})")
    print(f"ggym data URL once the embargo ends: {site}/records/{dep['record_id']}/files")


if __name__ == "__main__":
    main()
