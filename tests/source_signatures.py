"""Build-time, merge and backfill parity for exact contig multiset identities."""

import csv
import hashlib
import io
import pathlib
import shutil
import struct
import subprocess
import sys
import tempfile

binary = pathlib.Path(sys.argv[1]).resolve()


def run(*args, success=True):
    p = subprocess.run(
        [str(binary), *map(str, args)], capture_output=True, text=True, timeout=90
    )
    if (p.returncode == 0) != success:
        raise AssertionError((args, p.returncode, p.stdout[-1500:], p.stderr[-1500:]))
    return p.stdout


def directory(p):
    with p.open("rb") as f:
        f.seek(-128, 2)
        tail = f.read(128)
        offset, length = struct.unpack_from("<QQ", tail, 8)
        f.seek(offset)
        toc = f.read(length)
    n = struct.unpack_from("<Q", toc, 24)[0]
    return hashlib.sha256(toc + tail).hexdigest(), [
        toc[128 + 112 * i : 240 + 112 * i] for i in range(n)
    ]


def fingerprint(contigs):
    entries = sorted(
        (len(c), hashlib.sha256(c.upper().encode()).digest()) for c in contigs
    )
    return (
        sum(n for n, _ in entries),
        len(entries),
        hashlib.sha256(
            b"".join(n.to_bytes(8, "big") + h for n, h in entries)
        ).hexdigest(),
    )


def signatures(p):
    rows = csv.DictReader(io.StringIO(run("source-signatures", p)), delimiter="\t")
    return {
        r["accession"]: (int(r["bp"]), int(r["contigs"]), r["contig_multiset_sha256"])
        for r in rows
    }


with tempfile.TemporaryDirectory(dir=sys.argv[2] if len(sys.argv) > 2 else None) as tmp:
    d = pathlib.Path(tmp)
    repeat = "acgTN" * 900
    other = "ACGTRYSWN" * 500
    source = {
        "A": [repeat, repeat, other],
        "B": [other, repeat, repeat],
        "C": [other, repeat],
        "D": ["N" * 400, other],
    }
    expected = {k: fingerprint(v) for k, v in source.items()}
    assert expected["A"] == expected["B"] and expected["A"] != expected["C"]

    def manifest(name, accessions):
        lines = ["accession\ttaxonomy\tfile_path\n"]
        for k in accessions:
            fa = d / (k + ".fa")
            fa.write_text(
                "".join(
                    f">{k}-{i}\n{x[:53]}\n{x[53:]}\n" for i, x in enumerate(source[k])
                )
            )
            lines.append(
                f"{k}\td__Bacteria;p__P;c__C;o__O;f__F;g__Gen{k};s__spec{k}\t{fa}\n"
            )
        tsv = d / (name + ".tsv")
        tsv.write_text("".join(lines))
        return tsv

    def build(tsv, path, *opts):
        run("build", "-i", tsv, "-o", path, "-t", "2", "--no-pcore", "--no-gstx", *opts)

    src = manifest("all", source)
    archive = d / "local.gpk"
    build(src, archive)
    assert signatures(archive) == expected
    parallel = d / "parallel.gpk"
    build(src, parallel, "-p", "2")
    assert signatures(parallel) == expected
    manifest_dir = d / "nfs"
    manifest_dir.mkdir()
    combined = d / "coordinated.gpk"
    server = subprocess.Popen(
        [
            binary,
            "coordinator",
            "--nfs-dir",
            manifest_dir,
            "--workers",
            "2",
            "-o",
            combined,
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    workers = []
    try:
        for i, names in enumerate((("A", "C"), ("B", "D"))):
            tsv = manifest("worker" + str(i), names)
            workers.append(
                subprocess.Popen(
                    [
                        binary,
                        "build",
                        "-i",
                        tsv,
                        "-o",
                        d / f"w{i}",
                        "-t",
                        "2",
                        "--no-pcore",
                        "--no-gstx",
                        "--coordinator",
                        f"{manifest_dir}:{combined}",
                    ],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                )
            )
        for proc in [*workers, server]:
            log, _ = proc.communicate(timeout=90)
            assert proc.returncode == 0, log
    finally:
        for proc in [*workers, server]:
            if proc.poll() is None:
                proc.kill()
                proc.wait()
    assert signatures(combined) == expected
    assert sum(s[:4] == b"SHRD" for s in directory(combined)[1]) >= 2
    # Rebuild through native shard decoding. Source names and contigs must still
    # agree with the independent inputs after coordinated GID/SHRD/GIDX assignment.
    rebuilt = d / "redecoded.gpk"
    run(
        "build",
        "--from-gpk",
        combined,
        "-o",
        rebuilt,
        "-t",
        "2",
        "--no-pcore",
        "--no-gstx",
    )
    assert signatures(rebuilt) == expected
    sid, old = directory(archive)
    assert run("source-directory-sha256", archive).strip() == sid
    empty = d / "empty.acc"
    empty.touch()
    empty_fasta = d / "empty.fa"
    run("extract", archive, "--accessions-file", empty, "-o", empty_fasta)
    assert empty_fasta.read_bytes() == b""
    run("extract", archive, "--accession", "../escape", "--output-dir", d / "out", success=False)
    run("dedup", archive, "--groups", archive, "--dry-run", success=False)
    assert directory(archive)[0] == sid
    ids = d / "ids.tsv"
    run("source-signatures", archive, "-o", ids)
    canon = d / "canon.tsv"
    header = (
        "accession\tsource_part\tcanonical_accession\tcanonical_part\tsequence_sha256\n"
    )

    def routes():
        return header + "".join(
            f'{a}\t4\t{"A" if a=="B" else "OTHER" if a=="D" else a}\t{1 if a=="D" else 4}\t{expected[a][2]}\n'
            for a in source
        )

    canon.write_text(routes())
    staged = d / "staged.gpk"
    shutil.copyfile(archive, staged)

    def update(success=True, binding=sid):
        run(
            "add-source-signatures",
            staged,
            "--input",
            ids,
            "--canonical-map",
            canon,
            "--part",
            "4",
            "--expect-directory-sha256",
            binding,
            success=success,
        )

    original_ids = ids.read_text()
    old_hash = expected["D"][2]
    ids.write_text(original_ids.replace(old_hash, "0" * 64))
    canon.write_text(routes().replace(old_hash, "0" * 64))
    update(False)
    assert directory(staged)[0] == sid
    ids.write_text(original_ids)
    canon.write_text(routes())
    update(False, "0" * 64)
    canon.write_text(routes().replace("B\t4\tA", "B\t4\tC"))
    update(False)
    assert directory(staged)[0] == sid
    canon.write_text(routes())
    update()
    after, desc = directory(staged)
    assert after != sid and [s for s in desc if s[:4] not in (b"SSIG", b"SCAL")] == [
        s for s in old if s[:4] != b"SSIG"
    ]
    assert signatures(staged) == expected and set(
        run("source-canonicals", staged).splitlines()
    ) == set(routes().splitlines())
    update()
    assert directory(staged)[0] == after
    # Simulate interruption during the pending range copy, after validation and
    # journal fsync. Recovery must complete the same bytes on the same inode.
    sealed = staged.read_bytes()
    orig_size = archive.stat().st_size
    stat = staged.stat()
    journal = pathlib.Path(str(staged) + ".source-identity.pending")
    with journal.open("wb") as f:
        f.write(
            struct.pack(
                "<QQQQII", 0x3150445547495353, stat.st_ino, stat.st_dev, orig_size, 4, 0
            )
        )
        f.write(
            bytes.fromhex(sid)
            + hashlib.sha256(ids.read_bytes()).digest()
            + hashlib.sha256(canon.read_bytes()).digest()
        )
        f.seek(orig_size)
        f.write(sealed[orig_size:])
    with staged.open("r+b") as f:
        f.truncate(orig_size + (len(sealed) - orig_size) // 2)
    update()
    assert staged.read_bytes() == sealed and not journal.exists()
    run("rm", staged, "B")
    assert signatures(staged) == {a: v for a, v in expected.items() if a != "B"}
    source["E"] = ["AaNn" * 250]
    run("add", staged, "-i", manifest("append", ["E"]))
    with_new = {a: v for a, v in expected.items() if a != "B"}
    with_new["E"] = fingerprint(source["E"])
    assert signatures(staged) == with_new
    run("source-canonicals", staged, success=False)
