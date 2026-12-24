"""`zostera` command line. Every command is adapted from project-herring-copy
(VENDORED_FROM_HERRING.md)."""
from __future__ import annotations

import sys
from pathlib import Path

import click

from zostera import __version__
from zostera.paths import find_repo


def _repo() -> Path:
    try:
        return find_repo()
    except FileNotFoundError as exc:
        raise click.ClickException(str(exc)) from None


def _table(rows: list[dict], columns: list[str]) -> str:
    if not rows:
        return "(none)"
    widths = {c: max(len(c), *(len(str(r.get(c, ""))) for r in rows)) for c in columns}
    lines = ["  ".join(c.ljust(widths[c]) for c in columns),
             "  ".join("-" * widths[c] for c in columns)]
    lines += ["  ".join(str(r.get(c, "")).ljust(widths[c]) for c in columns) for r in rows]
    return "\n".join(lines)


@click.group()
@click.version_option(__version__, prog_name="zostera")
def main():
    """Eelgrass copy number and structural variation from public genomic data."""


@main.command("mirror-fastq")
@click.option("--accession", "accessions", multiple=True,
              help="BioProject to mirror (repeatable; default: every project in data/mirror_projects.yaml, in that order).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Mirror into this local directory instead of the data host's upload_target.")
@click.option("--staging", default=None, type=click.Path(file_okay=False),
              help="Where files are downloaded and checked before upload "
                   "(default: $ZOSTERA_MIRROR_STAGING, else $ZOSTERA_RAW/.mirror-staging).")
@click.option("--source", type=click.Choice(["ncbi", "ena"]), default="ncbi", show_default=True,
              help="ncbi: .sra from NCBI's S3 bucket converted with fasterq-dump, ENA as fallback per run; "
                   "ena: ENA's FASTQ only.")
@click.option("--jobs", default=4, show_default=True, help="Runs fetched at once.")
@click.option("--threads", default=4, show_default=True, help="fasterq-dump / pigz threads per run (ncbi).")
@click.option("--tmp", default=None, type=click.Path(file_okay=False),
              help="fasterq-dump scratch, ideally fast local disk (default: <staging>/tmp).")
@click.option("--limit-rate", "rate_mb", default=None, type=float, help="Total download rate cap, MB/s.")
@click.option("--max-gb", default=None, type=float,
              help="Stop starting new files once this much has been queued in this run.")
@click.option("--min-free-gb", default=50, show_default=True, type=float,
              help="Leave a run for later if it would take the staging or tmp disk below this much free "
                   "(an NCBI run needs about 10x its gzipped size while it converts).")
@click.option("--library-strategy", "library_strategies", multiple=True,
              help="Mirror runs with this ENA library_strategy (repeatable; default: those in "
                   "data/mirror_projects.yaml). Projects listed in metadata/samples.tsv use its include column.")
@click.option("--no-verify-remote", is_flag=True, help="Skip re-computing each MD5 on the data host.")
@click.option("--no-verify-fastq", is_flag=True,
              help="Skip decompressing ENA downloads to check whole records and ENA's read count.")
@click.option("--plan", "plan_only", is_flag=True, help="Show what is mirrored and what is left; download nothing.")
def mirror_fastq_cmd(accessions, dest, staging, source, jobs, threads, tmp, rate_mb, max_gb, min_free_gb,
                     library_strategies, no_verify_remote, no_verify_fastq, plan_only):
    """Prefetch public eelgrass FASTQ to the data host (gannet), verified and resumable.

    By default each run is taken from NCBI as .sra (MD5-checked), converted with
    fasterq-dump and checked against ENA's read and base counts; ENA's FASTQ
    (MD5-checked) is the fallback. Safe to rerun, e.g. nightly from cron on
    raven: files already mirrored are skipped, partial downloads resume, and a
    second copy started while one is running exits at once.
    """
    from zostera.mirror import (
        LocalStore,
        MirrorError,
        SSHStore,
        configured_accessions,
        default_staging,
        load_data_host,
        mirror,
        plan_mirror,
    )

    repo = _repo()
    accs = list(accessions) or configured_accessions(repo)
    try:
        store = LocalStore(Path(dest)) if dest else SSHStore(load_data_host(repo)["upload_target"])
        if plan_only:
            plans = plan_mirror(repo, accs, store, library_strategies=list(library_strategies) or None)
        else:
            res = mirror(repo, accs, store, staging=Path(staging) if staging else default_staging(repo),
                         jobs=jobs, rate_mb=rate_mb, max_gb=max_gb, min_free_gb=min_free_gb, verify_remote=not no_verify_remote, verify_fastq=not no_verify_fastq,
                         source=source, threads=threads, tmp=Path(tmp) if tmp else None,
                         library_strategies=list(library_strategies) or None, log=click.echo)
            if res["locked"]:
                click.echo("Another mirror-fastq is running with this staging directory; nothing to do.")
                return
            plans = res["plans"]
    except MirrorError as exc:
        raise click.ClickException(str(exc)) from None

    just_done = set() if plan_only else set(res["mirrored"])
    rows = []
    for p in plans:
        todo = [f for f in p["todo"] if f"{p['accession']}/{f['file']}" not in just_done]
        if p.get("error"):
            rows.append({"accession": p["accession"], "files": "", "GB": "", "mirrored": "", "left GB": "",
                         "state": f"error: {p['error'][:60]}"})
            continue
        total = sum(int(f["bytes"] or 0) for f in p["files"]) / 1e9
        left = sum(int(f["bytes"] or 0) for f in todo) / 1e9
        done = len(p["files"]) - len(todo)
        rows.append({"accession": p["accession"], "files": len(p["files"]), "GB": f"{total:.1f}",
                     "mirrored": done, "left GB": f"{left:.1f}",
                     "state": "complete" if p["files"] and not todo else ("no files" if not p["files"] else "")})
    if plan_only:
        click.echo(f"Mirror at {store.label}\n")
    else:
        click.echo(f"\nMirrored {len(res['mirrored'])} file(s), {res['bytes'] / 1e9:.1f} GB this run "
                   f"({res['sources']['ncbi_sra']} converted from NCBI, {res['sources']['ena']} from ENA).\n")
    click.echo(_table(rows, ["accession", "files", "GB", "mirrored", "left GB", "state"]))
    for p in plans:
        for n in p.get("notes", []):
            click.echo(click.style(f"  {p['accession']}: {n}", fg="yellow"))
    if not plan_only and res["failed"]:
        click.echo(click.style(f"\n{len(res['failed'])} failed:", fg="red"))
        for what, why in res["failed"]:
            click.echo(click.style(f"  {what}: {why}", fg="red"))
        sys.exit(1)




@main.command("fetch-reference")
@click.option("--assembly", default=None,
              help="Assembly id or accession from data/reference/genome_assemblies.yaml (default: the one marked default).")
@click.option("--dest", default=None, type=click.Path(file_okay=False),
              help="Bundle directory (default: $ZOSTERA_REFERENCE/<NAME>, else data/reference/<NAME>).")
@click.option("--plan", "plan_only", is_flag=True,
              help="Show what would be fetched, with the hosts' MD5s; download nothing. Needs no login.")
@click.option("--check", "check_only", is_flag=True, help="Verify an existing bundle against its provenance.")
def fetch_reference_cmd(assembly, dest, plan_only, check_only):
    """Fetch, MD5-verify and derive a reference bundle (genome, annotation, chrom.sizes, gene BEDs).

    The source is the assembly's `source:` in the registry: NCBI, Figshare, or
    JGI Phytozome. JGI needs a login to download: set ZOSTERA_JGI_TOKEN to your
    JGI API token, or put the files in the bundle directory yourself.
    """
    from http.client import HTTPException

    from zostera.reference import (
        ReferenceError,
        bundle_name,
        check_bundle,
        default_bundle_dir,
        fetch_bundle,
        plan_bundle,
        resolve_assembly,
    )

    repo = _repo()
    try:
        record = resolve_assembly(repo, assembly)
        target = Path(dest) if dest else default_bundle_dir(repo, bundle_name(record))
        if check_only:
            problems = check_bundle(target)
            for p in problems:
                click.echo(click.style(f"problem: {p}", fg="red"))
            if problems:
                sys.exit(1)
            click.echo(f"ok: {target} matches its provenance")
            return
        if plan_only:
            plan = plan_bundle(repo, assembly)
            click.echo(f"{record['assembly_id']} ({plan['source']}) -> {target}")
            for f in plan["files"]:
                note = f"  [JGI: {f.get('status') or 'status unknown'}, login needed]" if f.get("needs_token") else ""
                click.echo(f"  {f['local']:12} {f['md5']}  {f['url']}{note}")
            return
        prov = fetch_bundle(repo, assembly, dest=target, log=click.echo)
    except ReferenceError as exc:
        raise click.ClickException(str(exc)) from None
    except (OSError, HTTPException, ValueError) as exc:
        raise click.ClickException(f"could not read from the source (retried): {exc}") from None

    click.echo(f"\n{prov['assembly_id']}: {prov['sequences']:,} sequences, {prov['genome_length'] / 1e6:.1f} Mb")
    for name, n in prov["feature_counts"].items():
        click.echo(f"  {name:6} {n:>9,}")
    if prov["annotation_release_matches_registry"] is False:
        click.echo(click.style(
            f"\nThe GTF says {prov['gtf_header'].get('annotation-source')!r}, not the registered "
            f"{prov['registered_annotation_release']!r}. Update genome_assemblies.yaml before using this bundle.",
            fg="red"))
        sys.exit(1)
    click.echo(f"\nWrote {target}/reference_provenance.json")


@main.command("build-dashboard")
@click.option("--out", default=None, type=click.Path(dir_okay=False), help="Default: site/data.json.")
@click.option("--no-ena", is_flag=True, help="Do not ask ENA for each project's FASTQ sizes.")
@click.option("--no-mirror", is_flag=True,
              help="Do not read gannet: neither the mirror ledgers nor the QC and copy number tables.")
@click.option("--jobs", default=8, show_default=True, help="ENA and gannet requests at once.")
@click.option("--remote", default="origin", show_default=True)
def build_dashboard_cmd(out, no_ena, no_mirror, jobs, remote):
    """Write site/data.json for the GitHub Pages dashboard (site/index.html)."""
    import urllib.error
    from concurrent.futures import ThreadPoolExecutor

    from zostera.dashboard import build, results_summary, write
    from zostera.ena import ENAError
    from zostera.mirror import (
        LEDGER_NAME,
        MirrorError,
        configured_accessions,
        load_data_host,
        read_ledger_text,
        wanted_files,
    )
    from zostera.net import get_text

    repo = _repo()
    accs = configured_accessions(repo)

    def ena(acc):
        try:
            return wanted_files(repo, acc)[0]
        except (ENAError, MirrorError, urllib.error.URLError, OSError) as exc:
            click.echo(click.style(f"ENA unreadable for {acc}: {exc}", fg="yellow"), err=True)
            return None

    base = load_data_host(repo).get("url_base")

    def ledger(acc):
        """The ledger; {} when nothing is mirrored yet; an exception when gannet cannot be read."""
        try:
            return read_ledger_text(get_text(f"{base.rstrip('/')}/raw/{acc}/{LEDGER_NAME}"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {}
            return exc
        except (urllib.error.URLError, OSError) as exc:
            return exc

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        wanted = {acc: None for acc in accs} if no_ena else dict(zip(accs, pool.map(ena, accs), strict=True))
        ledgers = None
        if base and not no_mirror:
            got = dict(zip(accs, pool.map(ledger, accs), strict=True))
            bad = next((v for v in got.values() if isinstance(v, Exception)), None)
            if bad is None:
                ledgers = got
            else:
                click.echo(click.style(f"gannet mirror unreadable: {bad}", fg="yellow"), err=True)

    results = _dashboard_results(repo, base, jobs) if base and not no_mirror else None
    if results is not None:
        results = results_summary(*results)
    data = build(repo, wanted=wanted, ledgers=ledgers, repo_url=_repo_url(repo, remote), url_base=base,
                 results=results)
    path = write(data, Path(out) if out else repo / "site" / "data.json")
    t = data["totals"]
    click.echo(f"Wrote {path}: {t['projects']} projects, {t['runs']} runs, {t['gb_planned']} GB planned, "
               f"{t['mirrored_gb']} GB on gannet ({t['projects_complete']} complete), "
               f"{t['plants_aligned']} plants aligned")


def _dashboard_results(repo: Path, base: str, jobs: int) -> tuple[list, list, str] | None:
    """Gannet's QC table, every copy number QC row of the BioProjects in it, and the
    table's URL; None (with a warning) when the QC table cannot be read. A BioProject
    whose copy number table is missing just has no fit."""
    import csv
    import io
    import urllib.error
    from concurrent.futures import ThreadPoolExecutor

    from zostera.net import get_text
    from zostera.reference import ReferenceError, bundle_name, resolve_assembly

    def tsv(text: str) -> list[dict]:
        return list(csv.DictReader(io.StringIO(text), delimiter="\t"))

    try:
        asm = bundle_name(resolve_assembly(repo))
    except (ReferenceError, OSError, KeyError) as exc:
        click.echo(click.style(f"results not read: {exc}", fg="yellow"), err=True)
        return None
    root = base.rstrip("/")
    qc_url = f"{root}/qc/alignment_qc.{asm}.tsv"
    try:
        qc = tsv(get_text(qc_url))
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return [], [], qc_url
        click.echo(click.style(f"gannet QC table unreadable: {exc}", fg="yellow"), err=True)
        return None
    except (urllib.error.URLError, OSError) as exc:
        click.echo(click.style(f"gannet QC table unreadable: {exc}", fg="yellow"), err=True)
        return None

    def cn(bp: str) -> list[dict]:
        try:
            return tsv(get_text(f"{root}/copynumber/{bp}/{bp}.{asm}.cn_qc.tsv"))
        except (urllib.error.URLError, OSError) as exc:
            click.echo(click.style(f"no copy number table for {bp}: {exc}", fg="yellow"), err=True)
            return []

    bps = sorted({r.get("bioproject") for r in qc} - {None, ""})
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        cn_rows = [row for part in pool.map(cn, bps) for row in part]
    return qc, cn_rows, qc_url


def _repo_url(repo: Path, remote: str) -> str:
    """The GitHub URL of the repository: from Actions' environment, else the remote."""
    import os
    import re
    import subprocess

    if os.environ.get("GITHUB_REPOSITORY"):
        return f"{os.environ.get('GITHUB_SERVER_URL', 'https://github.com')}/{os.environ['GITHUB_REPOSITORY']}"
    origin = subprocess.run(["git", "remote", "get-url", remote], cwd=repo, capture_output=True,
                            text=True).stdout.strip()
    m = re.search(r"github\.com[:/](.+?)(\.git)?$", origin)
    return f"https://github.com/{m.group(1)}" if m else ""


@main.command("samples")
@click.option("--fetch", is_flag=True,
              help="Fetch the BioSample records again (NCBI and ENA) into metadata/biosample-attributes-<today>.tsv first.")
@click.option("--check", "check_only", is_flag=True,
              help="Exit 1 if metadata/samples.tsv differs from what the inputs give; write nothing.")
def samples_cmd(fetch, check_only):
    """Build metadata/samples.tsv: one row per mirrored run, with site, coordinates and expected genet.

    Built from metadata/ena-runs-*.tsv, filtered as the mirror filters, and the
    latest metadata/biosample-attributes-*.tsv. Needs the network only with --fetch.
    """
    import datetime

    from zostera.samples import (
        SAMPLES,
        SamplesError,
        build_rows,
        fetch_biosamples,
        latest_attributes,
        mirrored_runs,
        read_attributes,
        render,
        summarize,
        write_attributes,
        write_samples,
    )

    repo = _repo()
    try:
        runs = mirrored_runs(repo)
        if fetch:
            attrs = repo / "metadata" / f"biosample-attributes-{datetime.date.today().isoformat()}.tsv"
            write_attributes(attrs, fetch_biosamples([r["sample_accession"] for r in runs]))
            click.echo(f"Wrote {attrs.relative_to(repo)}")
        attrs = latest_attributes(repo)
        if attrs is None:
            raise click.ClickException("No metadata/biosample-attributes-*.tsv; run `zostera samples --fetch`.")
        rows = build_rows(runs, read_attributes(attrs))
    except SamplesError as exc:
        raise click.ClickException(str(exc)) from None
    except OSError as exc:
        raise click.ClickException(f"could not read BioSample records: {exc}") from None

    target = repo / SAMPLES
    if check_only:
        if not target.exists() or target.read_text() != render(rows):
            click.echo(click.style(f"{SAMPLES} is not what the inputs give; run `zostera samples`.", fg="red"))
            sys.exit(1)
        click.echo(f"ok: {SAMPLES} matches {attrs.name} and the run tables")
        return
    write_samples(target, rows)
    click.echo(f"Wrote {SAMPLES}: {len(rows)} runs, {len({r['sample_accession'] for r in rows})} samples, "
               f"{len({r['bioproject'] for r in rows})} BioProjects (BioSample records: {attrs.name})\n")
    click.echo(_table(summarize(rows), ["dataset", "role", "samples", "runs", "sites", "expected_genets",
                                        "with_coords", "depth_x"]))


@main.command("samplesheet")
@click.option("--accession", "accessions", multiple=True, help="BioProject (repeatable).")
@click.option("--dataset", default=None,
              help="Every BioProject of this dataset in metadata/samples.tsv (e.g. jgi_range_wide).")
@click.option("--out", default=None, type=click.Path(dir_okay=False),
              help="Default: samplesheets/<ACCESSION or DATASET>.tsv.")
@click.option("--run", "runs", multiple=True, help="Only this run (repeatable).")
@click.option("--limit", default=None, type=int, help="At most this many plants (first by sample_id).")
@click.option("--ledger", default=None, type=click.Path(exists=True, dir_okay=False),
              help="Read this mirror_manifest.tsv instead of gannet's (one --accession only).")
@click.option("--jobs", default=8, show_default=True, help="ENA and gannet requests at once.")
@click.option("--skip-aligned", is_flag=True,
              help="Leave out plants whose CRAM is already on gannet (before --limit), for the next batch.")
@click.option("--assembly", default=None,
              help="Assembly for --skip-aligned (default: the registry's default).")
def samplesheet_cmd(accessions, dataset, out, runs, limit, ledger, jobs, skip_aligned, assembly):
    """Write the workflows/align sample sheet for the runs already on gannet.

    Plants and runs come from metadata/samples.tsv (only runs marked include),
    files from ENA's run report, and a run is kept only when all its files are
    in the gannet ledger with ENA's current MD5. Aligned plants are left out
    and --limit applied before ENA is asked, so only the BioProjects of the
    plants needed are looked up.
    """
    import urllib.error
    from concurrent.futures import ThreadPoolExecutor

    from zostera import samplesheet
    from zostera.ena import ENAError
    from zostera.mirror import LEDGER_NAME, MirrorError, load_data_host, read_ledger_text
    from zostera.net import get_text

    if bool(accessions) == bool(dataset):
        raise click.UsageError("Give --accession (repeatable) or --dataset, not both.")
    if ledger and (dataset or len(accessions) != 1):
        raise click.UsageError("--ledger goes with a single --accession.")
    repo = _repo()
    try:
        accs = samplesheet.accessions_for(repo, accessions=list(accessions), dataset=dataset)
    except samplesheet.SampleSheetError as exc:
        raise click.ClickException(str(exc)) from None
    base = None if ledger else (load_data_host(repo).get("url_base") or "").rstrip("/")
    if not ledger and not base:
        raise click.ClickException("data/data_host.yaml has no url_base; pass --ledger.")

    def one(acc):
        if ledger:
            text = Path(ledger).read_text()
        else:
            try:
                text = get_text(f"{base}/raw/{acc}/{LEDGER_NAME}")
            except urllib.error.HTTPError as exc:
                if exc.code != 404:
                    raise click.ClickException(f"{acc}: could not read the gannet ledger: {exc}") from None
                text = ""
            except (urllib.error.URLError, OSError) as exc:
                raise click.ClickException(f"gannet unreachable: {exc}") from None
        if not text.strip():
            return acc, [], ["nothing on gannet yet"]
        try:
            return (acc, *samplesheet.build(repo, acc, read_ledger_text(text), runs=list(runs) or None))
        except (ENAError, MirrorError, urllib.error.URLError, OSError) as exc:
            raise click.ClickException(f"{acc}: could not read ENA's run report: {exc}") from None
        except samplesheet.SampleSheetError as exc:
            raise click.ClickException(str(exc)) from None

    plant_list = samplesheet.plants(repo, accs, list(runs) or None)
    done: list[str] = []
    if skip_aligned:
        from zostera.net import url_exists
        from zostera.reference import ReferenceError, bundle_name, resolve_assembly

        gbase = (load_data_host(repo).get("url_base") or "").rstrip("/")
        try:
            asm = bundle_name(resolve_assembly(repo, assembly))
        except ReferenceError as exc:
            raise click.ClickException(str(exc)) from None
        urls = sorted({samplesheet.aligned_url(gbase, p, asm) for p in plant_list})
        try:
            with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
                present = {u for u, ok in zip(urls, pool.map(url_exists, urls), strict=True) if ok}
        except (urllib.error.URLError, OSError) as exc:
            raise click.ClickException(f"could not ask gannet which plants are aligned: {exc}") from None
        plant_list, done = samplesheet.skip_aligned(plant_list, present.__contains__, gbase, asm)
        if done:
            click.echo(f"note: {len(done)} plant(s) already aligned on gannet, left out", err=True)
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        rows, results = samplesheet.collect(plant_list, one, limit, pool.map)
    waiting = []
    for acc, (_, acc_rows, notes) in results.items():
        if not acc_rows:
            waiting.append(acc)
            continue
        for n in notes:
            click.echo(click.style(f"note: {acc}: {n}", fg="yellow"), err=True)
    if waiting and len(results) > 1:
        click.echo(click.style(f"note: {len(waiting)} of {len(results)} BioProject(s) asked have no run on "
                               "gannet yet", fg="yellow"), err=True)
    rows = samplesheet.limit_samples(rows, limit)
    if not rows:
        what = f"{', '.join(accs[:3])}{'...' if len(accs) > 3 else ''}"
        if skip_aligned and done:
            raise click.ClickException(f"every plant of {what} on gannet is already aligned")
        raise click.ClickException(f"no run of {what} is fully on gannet yet")
    name = dataset or (accs[0] if len(accs) == 1 else "samplesheet")
    path = samplesheet.write(rows, Path(out) if out else repo / "samplesheets" / f"{name}.tsv")
    click.echo(f"Wrote {path}: {len(rows)} run(s), {len({r['sample_id'] for r in rows})} plant(s), "
               f"{len({r['bioproject'] for r in rows})} BioProject(s)")


def _assembly_and_bundle(repo: Path, assembly: str | None, reference_dir: str | None) -> tuple[str, Path]:
    """Assembly name as the align workflow writes it into file names, and its bundle directory.

    The workflow names files after the bundle directory (`genome_assembly`), so
    a --reference-dir given without --assembly names the assembly too.
    """
    from zostera.reference import bundle_name, default_bundle_dir, resolve_assembly

    if reference_dir and not assembly:
        return Path(reference_dir).name, Path(reference_dir)
    name = bundle_name(resolve_assembly(repo, assembly))
    return name, Path(reference_dir) if reference_dir else default_bundle_dir(repo, name)


def _results_dir(results: str | None) -> Path:
    import os

    base = results or os.environ.get("ZOSTERA_RESULTS")
    if not base:
        raise click.ClickException("set ZOSTERA_RESULTS or pass --results")
    return Path(base)


@main.command("qc")
@click.option("--bioproject", "bioprojects", multiple=True,
              help="Only this BioProject (repeatable; default: every one under alignments/).")
@click.option("--assembly", default=None,
              help="Assembly the plants were aligned to (default: the registry's default).")
@click.option("--results", default=None, type=click.Path(file_okay=False, exists=True),
              help="Align workflow outdir (default: $ZOSTERA_RESULTS).")
@click.option("--reference-dir", default=None, type=click.Path(file_okay=False, exists=True),
              help="Reference bundle, for features/organelles.bed (default: $ZOSTERA_REFERENCE/<NAME>).")
@click.option("--out", default=None, type=click.Path(dir_okay=False),
              help="Default: <results>/qc/alignment_qc.<ASSEMBLY>.tsv.")
@click.option("--force", is_flag=True, help="Re-read every plant, ignoring cached summaries.")
def qc_cmd(bioprojects, assembly, results, reference_dir, out, force):
    """One row per aligned plant: mapping, duplication, organelle share, nuclear depth (docs/qc.md)."""
    from zostera import alignqc
    from zostera.reference import ReferenceError

    repo = _repo()
    res_dir = _results_dir(results)
    try:
        asm, bundle = _assembly_and_bundle(repo, assembly, reference_dir)
        rows, notes = alignqc.build(res_dir, repo, asm, bundle, bioprojects=list(bioprojects) or None,
                                    force=force, log=lambda m: None)
    except (alignqc.AlignQCError, ReferenceError) as exc:
        raise click.ClickException(str(exc)) from None
    for n in notes:
        click.echo(click.style(f"note: {n}", fg="yellow"), err=True)
    if not rows:
        raise click.ClickException(f"no plant aligned to {asm} could be summarised")
    path = alignqc.write(rows, Path(out) if out else res_dir / "qc" / f"alignment_qc.{asm}.tsv")
    show = ["sample_id", "bioproject", "nuclear_depth_q20", "mapped_pct", "duplication_pct", "organelle_pct",
            "evenness_q20", "flags"]
    click.echo(_table([{c: "NA" if r.get(c) is None else r[c] for c in show} for r in rows[:40]], show))
    if len(rows) > 40:
        click.echo(f"... and {len(rows) - 40} more")
    flagged = sum(bool(r["flags"]) for r in rows)
    click.echo(f"\nWrote {path}: {len(rows)} plant(s), {flagged} flagged")


@main.command("copynumber")
@click.option("--bioproject", required=True, help="BioProject whose depth tracks to convert.")
@click.option("--assembly", default=None,
              help="Assembly the plants were aligned to (default: the registry's default).")
@click.option("--results", default=None, type=click.Path(file_okay=False, exists=True),
              help="Align workflow outdir with depth/ (default: $ZOSTERA_RESULTS).")
@click.option("--reference-dir", default=None, type=click.Path(file_okay=False, exists=True),
              help="Reference bundle (default: $ZOSTERA_REFERENCE/<NAME>).")
@click.option("--sample", "samples", multiple=True, help="Only this plant (repeatable).")
@click.option("--min-mappability", default=0.9, show_default=True, type=float)
@click.option("--min-chrom-len", default=5_000_000, show_default=True, type=int,
              help="Fit only on sequences at least this long (v3.1: Chr01-Chr06 and scaffold_7).")
@click.option("--force", is_flag=True, help="Redo plants that already have copy number.")
def copynumber_cmd(bioproject, assembly, results, reference_dir, samples, min_mappability, min_chrom_len, force):
    """GC-correct and BUSCO-normalise depth into copy number, per plant and per BioProject.

    Writes <results>/copynumber/<BIOPROJECT>/ (docs/copynumber.md).
    """
    from zostera.copynumber import CopyNumberError, Params, run_bioproject
    from zostera.reference import ReferenceError

    repo = _repo()
    res_dir = _results_dir(results)
    try:
        asm, bundle = _assembly_and_bundle(repo, assembly, reference_dir)
        res = run_bioproject(res_dir, bioproject, asm, bundle, samples=list(samples) or None, force=force,
                             p=Params(min_mappability=min_mappability, min_chrom_len=min_chrom_len), log=click.echo)
    except (CopyNumberError, ReferenceError) as exc:
        raise click.ClickException(str(exc)) from None
    if res["skipped"]:
        click.echo(f"Already done (use --force to redo): {', '.join(res['skipped'])}")
    click.echo(f"Wrote {res['out_dir']}: {len(res['done'])} plant(s) now, "
               f"{len(res['done']) + len(res['skipped'])} in the cohort files")


@main.command("cn-correct")
@click.option("--bioproject", "bioprojects", multiple=True,
              help="Study to correct (repeatable; default: every study in data/cn_correction.yaml "
                   "that has copy number under <results>/copynumber/).")
@click.option("--assembly", default=None,
              help="Assembly the plants were aligned to (default: the registry's default).")
@click.option("--results", default=None, type=click.Path(file_okay=False),
              help="Align workflow outdir with copynumber/ (default: $ZOSTERA_RESULTS).")
@click.option("--from-gannet", is_flag=True,
              help="Fetch the study's cohort files from gannet into <results>/copynumber/<BP>/ first.")
@click.option("--url-base", default=None, help="Default: url_base in data/data_host.yaml.")
@click.option("--jobs", default=8, show_default=True, help="Reference studies fetched at once.")
def cn_correct_cmd(bioprojects, assembly, results, from_gannet, url_base, jobs):
    """Noise-scaled correction of gene copy number for noisy studies (docs/copynumber.md, "Library noise").

    Writes <BP>.<ASM>.genes.q20.cn.corrected.tsv.gz and <BP>.<ASM>.cn_correction.tsv
    beside the raw cohort files. Reads the reference plants from gannet over HTTPS.
    """
    import urllib.error

    from zostera.cncorrect import CorrectionError, load_config, run
    from zostera.mirror import load_data_host
    from zostera.net import get_bytes
    from zostera.reference import ReferenceError, bundle_name, resolve_assembly

    repo = _repo()
    res_dir = _results_dir(results)
    root = (url_base or load_data_host(repo).get("url_base") or "").rstrip("/")
    if not root:
        raise click.ClickException("data/data_host.yaml has no url_base; pass --url-base.")
    try:
        asm = bundle_name(resolve_assembly(repo, assembly))
        studies = list(bioprojects) or [bp for bp in load_config(repo)["studies"]
                                        if (res_dir / "copynumber" / bp).is_dir()]
        if not studies:
            click.echo("No study to correct under " + str(res_dir / "copynumber"))
            return
        for bp in studies:
            res = run(res_dir, bp, asm, repo, root, get_bytes, from_gannet=from_gannet, jobs=jobs,
                      log=click.echo)
            show = ["sample", "region", "busco_cn_mad", "corrected", "sc_frac_cn_1.5_2.5_raw",
                    "sc_frac_cn_1.5_2.5_corrected", "sc_dev_mad_raw", "sc_dev_mad_corrected"]
            rows = sorted(res["summary"], key=lambda r: r["busco_cn_mad"])
            click.echo(_table([{c: r[c] for c in show} for r in rows], show))
            click.echo(f"Wrote {', '.join(res['written'])}")
    except (CorrectionError, ReferenceError, urllib.error.URLError, OSError) as exc:
        raise click.ClickException(str(exc)) from None


@main.command("merge-gannet")
@click.option("--assembly", default=None,
              help="Assembly the plants were aligned to (default: the registry's default).")
@click.option("--results", default=None, type=click.Path(file_okay=False, exists=True),
              help="Align workflow outdir (default: $ZOSTERA_RESULTS).")
@click.option("--url-base", default=None, help="Default: url_base in data/data_host.yaml.")
def merge_gannet_cmd(assembly, results, url_base):
    """Add gannet's plants to this batch's QC table and copy number cohort files, before uploading.

    Run after `zostera qc` and `zostera copynumber`, before the rsync to gannet
    (bin/klone-upload.sbatch does all three). Reads gannet over HTTPS only.
    """
    import urllib.error

    from zostera.mirror import load_data_host
    from zostera.net import get_bytes
    from zostera.reference import ReferenceError, bundle_name, resolve_assembly
    from zostera.upload import UploadError, prepare

    repo = _repo()
    res_dir = _results_dir(results)
    root = (url_base or load_data_host(repo).get("url_base") or "").rstrip("/")
    if not root:
        raise click.ClickException("data/data_host.yaml has no url_base; pass --url-base.")
    try:
        asm = bundle_name(resolve_assembly(repo, assembly))
        prepare(res_dir, asm, root, get_bytes, log=click.echo)
    except (UploadError, ReferenceError, urllib.error.URLError, OSError) as exc:
        raise click.ClickException(str(exc)) from None
