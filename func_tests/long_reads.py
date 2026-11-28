"""Run with a kallisto executable built with -DMAX_KMER_SIZE=64 or higher."""

import csv
import json
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile


def write_fastq(path, reads):
    path.write_text("".join(
        f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for name, sequence in reads
    ))
    return path


def bus_records(path):
    data = path.read_bytes()
    text_length = struct.unpack_from("<I", data, 16)[0]
    return list(struct.iter_unpack("<QQiIII", data[20 + text_length:]))


def read_matrix(path):
    rows = path.read_text().splitlines()[2:]
    return {(int(row), int(col)): float(value)
            for row, col, value in map(str.split, rows)}


def check_rejected(path, reads):
    expected = {name: sequence for name, sequence in reads}
    lines = path.read_text().splitlines()
    assert len(lines) == 4 * len(expected), lines
    for i in range(0, len(lines), 4):
        header, sequence, separator, quality = lines[i:i + 4]
        assert header.startswith("@") and header.split()[0][1:] in expected, header
        assert expected.pop(header.split()[0][1:]) == sequence, sequence
        assert separator == "+" and quality == "I" * len(sequence), lines[i:i + 4]


def main(executable, work):
    def run(*args, expected=0):
        result = subprocess.run(
            [str(executable), *map(str, args)], cwd=work,
            text=True, capture_output=True, check=False, timeout=30,
        )
        assert result.returncode == expected, (args, result.returncode, result.stderr)
        return result

    def bus(name, reads, *args, technology="bulk", long=True, index="ref.idx", expected=0):
        out = work / name
        mode = ("--long",) if long else ()
        run("bus", "-i", index, "-x", technology, "-o", out, *mode, *args, *reads,
            expected=expected)
        return out

    def mapped(out):
        return json.loads((out / "run_info.json").read_text())["n_pseudoaligned"]

    def lengths(path):
        return [[float(value) for value in row.split()]
                for row in path.read_text().splitlines()]

    def ratios(path):
        return [[float(value) for value in row.split(",")] if row else []
                for row in path.read_text().splitlines()]

    rng = random.Random(4301)

    def dna(length):
        return "".join(rng.choices("ACGT", k=length))

    def rc(sequence):
        return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]

    a, b, tail = dna(700), dna(1000), dna(1100)
    (work / "ref.fa").write_text(f">a\n{a}\n>b\n{b}\n")
    run("index", "-i", "ref.idx", "-k", 63, "ref.fa")

    control_reads = [("a", a[:200]), ("b", b[:450])]
    controls = write_fastq(work / "controls.fq", control_reads)
    out = bus("controls", [controls])
    assert mapped(out) == 2
    assert lengths(out / "flens.txt") == [[137, 387]]

    # Equal mapped evidence in both orientations and in both block orders.
    reads = [("ab", a[:600] + b[:100]), ("ba", b[:100] + a[:600])]
    reads += [(name + "_rc", rc(sequence)) for name, sequence in reads]
    mixed = write_fastq(work / "mixed.fq", reads)
    out = bus("modes", [mixed], "--unstranded")
    assert mapped(out) == 4
    assert (out / "matrix.ec").read_text() == "0\t0\n"

    out = bus("modes-forward", [mixed], "--fr-stranded", "--num")
    assert [record[4] for record in bus_records(out / "output.bus")] == [0, 1]

    tie = write_fastq(work / "tie.fq", [("tie", a[:200] + "N" * 63 + b[:200])])
    out = bus("mode-tie", [tie])
    assert mapped(out) == 1
    assert (out / "matrix.ec").read_text() == "0\t0,1\n"

    # The short target ends inside a unitig of the long target.
    (work / "mosaic.fa").write_text(f">short\n{a[:400]}\n>long\n{a}\n")
    run("index", "-i", "mosaic.idx", "-k", 63, "mosaic.fa")
    read = a[100:600].lower()
    mosaic = write_fastq(work / "mosaic.fq", [("fwd", read), ("rev", rc(read.upper()))])
    out = bus("mosaic", [mosaic], index="mosaic.idx")
    assert mapped(out) == 2
    assert (out / "matrix.ec").read_text() == "0\t1\n"

    # A D-list k-mer must still veto a read even if the transcript has many hits.
    decoy = a[:300] + dna(300)
    (work / "decoy.fa").write_text(f">decoy\n{decoy}\n")
    run("index", "-i", "dlist.idx", "-k", 63, "--d-list=decoy.fa", "ref.fa")
    reads = write_fastq(work / "dlist.fq", [("exact", a[:300]), ("decoy", decoy),
                                           ("decoy_rc", rc(decoy))])
    out = bus("dlist", [reads], "--unstranded", index="dlist.idx")
    assert mapped(out) == 1

    suspect = ("low_support", a[:200] + tail)
    threshold_reads = write_fastq(work / "threshold.fq", [control_reads[0], suspect])
    out = bus("threshold-low", [threshold_reads], "--threshold", 0.1, "--unmapped")
    assert mapped(out) == 1
    check_rejected(out / "novel.fastq", [suspect])
    samples = ratios(out / "unmapped_ratio.txt")
    assert len(samples) == 1 and len(samples[0]) == 2, samples
    assert samples[0][0] == 0 and 0.8 < samples[0][1] < 0.99, samples
    assert mapped(bus("threshold-high", [threshold_reads], "--threshold", 0.99)) == 2

    # Window counts include length-k reads and ambiguous k-mers.
    boundary_reads = [("exact", a[:63]), ("unknown", "N" * 63),
                      ("too_short", a[:62]), ("partial", a[:63] + "N")]
    boundary = write_fastq(work / "boundary.fq", boundary_reads)
    out = bus("boundaries", [boundary], "--unmapped", "--threshold", 0.8)
    assert mapped(out) == 2
    assert ratios(out / "unmapped_ratio.txt") == [[0, 1, 1, 0.5]]
    check_rejected(out / "novel.fastq", boundary_reads[1:3])

    tech = "0,0,8:0,8,16:0,16,116"
    prefix = "ACGTACGTGCTAGCTA"
    sliced_reads = [("masked", prefix + tail[:100] + a[:300]),
                    ("included", prefix + a[:100] + tail[:300])]
    sliced = write_fastq(work / "sliced.fq", sliced_reads)
    for long in (False, True):
        out = bus(f"slice-{long}", [sliced], "--num", "--unstranded", technology=tech, long=long)
        assert mapped(out) == 1
        assert [record[4] for record in bus_records(out / "output.bus")] == [1]
    assert lengths(out / "flens.txt") == [[37, 937]]
    check_rejected(out / "novel.fastq", sliced_reads[:1])

    # Substitutions every 30 bases remove all 63-mer hits while retaining
    # enough shorter evidence in both orientations.
    mutated = list(a[:600])
    for pos in range(29, len(mutated), 30):
        mutated[pos] = "C" if mutated[pos] == "A" else "A"
    noisy = "".join(mutated)
    rescue_reads = [control_reads[0], ("noisy", noisy), ("noisy_rc", rc(noisy)),
                    ("unrelated", tail[:600])]
    rescue = write_fastq(work / "rescue.fq", rescue_reads)
    out = bus("adaptive", [rescue], "--unmapped", "--num")
    assert mapped(out) == 3 and ratios(out / "unmapped_ratio.txt") == [[0, 1, 1, 1]]
    assert (out / "matrix.ec").read_text() == "0\t0\n"
    check_rejected(out / "novel.fastq", rescue_reads[3:])
    out = bus("adaptive-stranded", [rescue], "--fr-stranded", "--num")
    assert [record[4] for record in bus_records(out / "output.bus")] == [0, 1]
    assert mapped(bus("strict-no-rescue", [rescue], "--threshold", 0.9999)) == 1
    bus("invalid-threshold", [rescue], "--threshold", "0.8oops", expected=1)
    quant_rescue = work / "quant-rescue"
    run("quant", "--long", "-P", "ONT", "-i", "ref.idx", "-o", quant_rescue, rescue)
    assert mapped(quant_rescue) == 3

    first = write_fastq(work / "sample-a.fq", [control_reads[0]])
    second = write_fastq(work / "sample-b.fq", [control_reads[1], ("bad", "N" * 64)])
    batch = work / "batch.tsv"
    batch.write_text(f"s1\t{first}\ns2\t{second}\n")
    out = bus("batch", [], "--batch", batch, "--unmapped", "-t", 2)
    assert mapped(out) == 2
    assert lengths(out / "flens.txt") == [[137, 937], [637, 387]]
    assert ratios(out / "unmapped_ratio.txt") == [[0], [0, 1]]

    (work / "test.ec").write_text("0\t0\n1\t1\n2\t0,1\n")
    (work / "test.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n2 3 6\n"
        "1 1 1\n1 2 1\n1 3 10\n2 1 1\n2 2 1\n2 3 10\n"
    )

    def tcc(name, file, *args, expected=0):
        output = work / name
        result = run("quant-tcc", "-i", out / "index.saved", "-e", "test.ec",
                     "-o", output, "-f", file, *args, "test.mtx", expected=expected)
        return output, result

    expected = {(1, 1): 137, (1, 2): 937, (2, 1): 637, (2, 2): 387}
    for name, platform in (("default", ()), ("pacbio", ("-P", "PacBio"))):
        output, _ = tcc(f"tcc-{name}", out / "flens.txt", "--long", *platform)
        assert read_matrix(output / "matrix.efflens.mtx") == expected
        abundance = read_matrix(output / "matrix.abundance.mtx")
        assert abundance[1, 1] > 10.9 and abundance[2, 2] > 10.9, abundance
    output, _ = tcc("tcc-ont", out / "flens.txt", "--long", "-P", "ONT")
    assert read_matrix(output / "matrix.efflens.mtx") == dict.fromkeys(expected, 1)

    (work / "decimal.txt").write_text("# effective lengths\n\n137.5\t387.25  \n")
    output, _ = tcc("tcc-decimal", "decimal.txt", "--long")
    assert read_matrix(output / "matrix.efflens.mtx") == {
        (1, 1): 137.5, (1, 2): 387.25, (2, 1): 137.5, (2, 2): 387.25
    }
    for name, contents in (("empty", ""), ("wrong-size", "137\n"),
                           ("bad-value", "137 1e\n"), ("extra", "1 1\n2 2\n3 3\n")):
        file = work / f"{name}.txt"
        file.write_text(contents)
        _, result = tcc(f"tcc-{name}", file, "--long", expected=1)
        assert "Error:" in result.stderr

    histogram = [0] * 1000
    histogram[100] = 50
    (work / "hist.txt").write_text(" ".join(map(str, histogram)) + "\n")
    output, _ = tcc("tcc-short", "hist.txt")
    assert read_matrix(output / "matrix.efflens.mtx") == {
        (1, 1): 601, (1, 2): 901, (2, 1): 601, (2, 2): 901
    }

    # Eight unique A reads and four A/B reads. The allocation floor
    # preserves the latter's evidence for B and all 12 counts.
    counts = work / "allocation.tsv"
    counts.write_text("0\t8\n2\t4\n")
    for name, options in (("regularized", ()), ("legacy", ("--long-em",))):
        output = work / name
        run("quant-tcc", "--long", "-P", "ONT", *options, "-i", out / "index.saved",
            "-e", "test.ec", "-o", output, counts)
        with (output / "abundance.tsv").open() as handle:
            assigned = [float(row["est_counts"]) for row in csv.DictReader(handle, delimiter="\t")]
        assert abs(sum(assigned) - 12) < 1e-5, assigned
        assert assigned[1] > 0.99 if name == "regularized" else assigned[1] < 1e-5, assigned

    quant = work / "quant"
    run("quant", "--long", "--fusion", "-i", "ref.idx", "-o", quant, controls, boundary)
    assert mapped(quant) == 4
    check_rejected(quant / "novel.fastq", boundary_reads[1:3])
    assert (quant / "fusion.txt").read_text().startswith("TYPE\tNAME1")
    with (quant / "abundance.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [float(row["eff_length"]) for row in rows] == [46, 387]

    for mode in ("estimated", "unit", "shrunk"):
        result = work / f"pacbio-length-{mode}"
        run("quant", "--long", "-P", "PacBio", "--long-effective-length", mode,
            "-i", "ref.idx", "-o", result, controls)
        assert mapped(result) == 2
        with (result / "abundance.tsv").open() as handle:
            eff = [float(row["eff_length"]) for row in csv.DictReader(handle, delimiter="\t")]
        if mode == "estimated":
            assert eff == [137, 387], eff
        elif mode == "unit":
            assert eff == [1, 1], eff
        else:
            assert 137 < eff[0] < eff[1] < 387, eff
    failure = run("quant", "--long", "-P", "ONT", "--long-effective-length", "unit",
                  "-i", "ref.idx", "-o", work / "invalid-length-option", controls, expected=1)
    assert "--long-effective-length accepts" in failure.stderr

    # Two nested isoforms share the entire ambiguous read. Only one has
    # its annotated 3-prime end at the read end. Independent singletons
    # establish that reads in this library reach the 3-prime end.
    reference = work / "endpoint.fa"
    reference.write_text(f">short\n{a[:420]}\n>long\n{a[:580]}\n>training\n{b}\n")
    run("index", "-i", "endpoint.idx", "-k", 63, reference)
    reads = [(f"ambiguous{i}", a[100:420]) for i in range(20)]
    reads += [(f"training{i}", b[-300-i:]) for i in range(30)]
    endpoint_reads = write_fastq(work / "endpoint.fq", reads)
    estimates = {}
    for model in ("sequence", "endpoints", "adaptive", "presence"):
        result = work / f"model-{model}"
        run("quant", "--long", "-P", "ONT", "--long-reference", reference,
            "--long-model", model, "-i", "endpoint.idx", "-o", result, endpoint_reads)
        assert mapped(result) == 50
        with (result / "abundance.tsv").open() as handle:
            rows = csv.DictReader(handle, delimiter="\t")
            counts = {row["target_id"]: float(row["est_counts"]) for row in rows}
        estimates[model] = counts
        assert abs(sum(counts.values()) - 50) < 0.0001, counts
    assert abs(estimates["sequence"]["short"] - 10) < 0.01, estimates
    assert estimates["endpoints"]["short"] > 19.0, estimates
    assert 19.0 < estimates["adaptive"]["short"] < 20, estimates
    assert estimates["presence"]["short"] > 19.0, estimates

    result = work / "ont-index-default"
    run("quant", "--long", "-P", "ONT", "--single-overhang",
        "-i", "endpoint.idx", "-o", result, endpoint_reads)
    assert mapped(result) == 50
    assert (result / "abundance.tsv").read_bytes() == (
        work / "model-adaptive" / "abundance.tsv").read_bytes()

    audit_result = work / "ont-audit"
    run("quant", "--long", "-P", "ONT", "--long-audit", "--long-solver", "em",
        "-i", "endpoint.idx", "-o", audit_result, endpoint_reads)
    with (audit_result / "long_audit.tsv").open() as handle:
        audit_rows = list(csv.DictReader(handle, delimiter="\t"))
    assert len(audit_rows) == 70
    for name, _ in reads:
        assert abs(sum(float(row["assigned_mass"]) for row in audit_rows
                       if row["read_id"] == name) - 1) < 1e-9
    with (audit_result / "abundance.tsv").open() as handle:
        plain = {row["target_id"]: float(row["est_counts"])
                 for row in csv.DictReader(handle, delimiter="\t")}
    assert all(abs(plain[t] - estimates["adaptive"][t]) < 1e-4 for t in plain), plain
    failure = run("quant", "--long", "-P", "ONT", "--long-audit", "--long-em",
                  "-i", "endpoint.idx", "-o", work / "invalid-audit", endpoint_reads, expected=1)
    assert "require read-specific long-read quantification" in failure.stderr

    for model in ("sequence", "endpoints", ""):
        result = work / f"pacbio-model-{model or 'default'}"
        flags = ("--long-model", model) if model else ()
        run("quant", "--long", "-P", "PacBio", "--long-reference", reference,
            *flags, "-i", "endpoint.idx", "-o", result, endpoint_reads)
        assert mapped(result) == 50
        with (result / "abundance.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert all(float(row["eff_length"]) == 1 for row in rows), rows
        counts = {row["target_id"]: float(row["est_counts"]) for row in rows}
        assert abs(sum(counts.values()) - 50) < 0.0001, counts
        if model == "sequence":
            assert abs(counts["short"] - 10) < 0.01, counts
        else:
            assert counts["short"] > 19, counts
            assert (result / "abundance.tsv").read_bytes() == (
                work / "pacbio-model-endpoints" / "abundance.tsv").read_bytes()
    for platform_option in (("-P", "PacBio"), ()):
        result = work / ("pacbio-index-default" if platform_option else "implicit-index-default")
        run("quant", "--long", *platform_option, "-i", "endpoint.idx",
            "-o", result, endpoint_reads)
        assert mapped(result) == 50
        assert (result / "abundance.tsv").read_bytes() == (
            work / "pacbio-model-endpoints" / "abundance.tsv").read_bytes()

    result = work / "long-compatibility-em"
    run("quant", "--long", "-P", "ONT", "--long-em", "-i", "endpoint.idx",
        "-o", result, endpoint_reads)
    with (result / "abundance.tsv").open() as handle:
        counts = {row["target_id"]: float(row["est_counts"])
                  for row in csv.DictReader(handle, delimiter="\t")}
    assert mapped(result) == 50
    assert counts == {"short": 10.0, "long": 10.0, "training": 30.0}, counts

    incomplete_reference = work / "incomplete.fa"
    incomplete_reference.write_text(
        f">short\n{a[:420]}{'A' * 500}\n>long\n{a[:580]}\n>training\n{b}\n"
    )
    run("index", "-i", "incomplete.idx", "-k", 63, incomplete_reference)
    result = work / "incomplete-index-default"
    incomplete_reads = write_fastq(work / "incomplete.fq",
        [(name, sequence[:-30] if name.startswith("ambiguous") else sequence)
         for name, sequence in reads])
    report = run("quant", "--long", "-P", "ONT", "--long-audit", "-i", "incomplete.idx",
                 "-o", result, incomplete_reads)
    assert "used read-specific evidence for 0 ambiguous reads" in report.stderr
    with (result / "abundance.tsv").open() as handle:
        counts = {row["target_id"]: float(row["est_counts"])
                  for row in csv.DictReader(handle, delimiter="\t")}
    assert mapped(result) == 50
    assert counts == {"short": 10.0, "long": 10.0, "training": 30.0}, counts
    with (result / "long_audit.tsv").open() as handle:
        fallback_rows = [row for row in csv.DictReader(handle, delimiter="\t")
                         if row["read_id"] == "ambiguous0"]
    assert {row["target_id"] for row in fallback_rows} == {"short", "long"}
    assert all(not row["sequence_score"] and float(row["assigned_mass"]) == 0.5
               for row in fallback_rows)

    full_reads = write_fastq(work / "full-length.fq",
        [("nested", a[:420])] + [(f"full{i}", b) for i in range(30)])
    result = work / "full-length-default"
    report = run("quant", "--long", "-P", "PacBio", "--long-audit", "-i", "endpoint.idx",
                 "-o", result, full_reads)
    assert "near-full-length calibration" in report.stderr
    with (result / "long_audit.tsv").open() as handle:
        evidence = {row["target_id"]: float(row["likelihood"])
                    for row in csv.DictReader(handle, delimiter="\t") if row["read_id"] == "nested"}
    assert set(evidence) == {"short", "long"}, evidence
    assert evidence["short"] > 0.99, evidence

    wide_ref = work / "wide.fa"
    extensions = ["".join(random.Random(i + 92).choices("ACGT", k=160)) for i in range(25)]
    wide_ref.write_text(f">short\n{a[:420]}\n>near\n{a[:430]}\n>training\n{b}\n" + "".join(
        f">extension{i}\n{a[:420]}{extension}\n" for i, extension in enumerate(extensions)))
    run("index", "-i", "wide.idx", "-k", 63, wide_ref)
    result = work / "wide-length"
    run("quant", "--long", "-P", "PacBio", "--long-audit", "-i", "wide.idx", "-o", result, full_reads)
    with (result / "long_audit.tsv").open() as handle:
        candidates = [row for row in csv.DictReader(handle, delimiter="\t") if row["read_id"] == "nested"]
    assert len(candidates) == 27, candidates
    assert {r["target_id"] for r in candidates if r["sequence_score"]} == {"short", "near"}
    assert sum(float(r["assigned_mass"]) for r in candidates if r["target_id"] == "short") > 0.99, candidates
    assert abs(sum(float(r["assigned_mass"]) for r in candidates) - 1) < 1e-9
    assert all(0 <= float(r["unmatched_kmer_fraction"]) <= 1 for r in candidates)

    result = work / "wide-ont-length"
    run("quant", "--long", "-P", "ONT", "--long-audit", "-i", "wide.idx",
        "-o", result, full_reads)
    with (result / "long_audit.tsv").open() as handle:
        candidates = [row for row in csv.DictReader(handle, delimiter="\t") if row["read_id"] == "nested"]
    assert len(candidates) == 27 and all(row["sequence_score"] for row in candidates), candidates
    assert abs(sum(float(r["assigned_mass"]) for r in candidates) - 1) < 1e-9

    truncated_reads = write_fastq(work / "wide-truncated.fq",
        [("nested", a[:420])] + [(f"truncated{i}", b[-250:]) for i in range(30)])
    result = work / "wide-truncated"
    report = run("quant", "--long", "-P", "PacBio", "--long-audit", "-i", "wide.idx",
                 "-o", result, truncated_reads)
    assert "near-full-length calibration" not in report.stderr
    with (result / "long_audit.tsv").open() as handle:
        candidates = [row for row in csv.DictReader(handle, delimiter="\t") if row["read_id"] == "nested"]
    assert len(candidates) == 27, candidates
    assert 2 <= sum(bool(row["sequence_score"]) for row in candidates) < len(candidates), candidates
    assert abs(sum(float(r["assigned_mass"]) for r in candidates) - 1) < 1e-9

    strand_ref = work / "wide-strand.fa"
    strand_ref.write_text(f">sense\n{a}\n>antisense\n{rc(a)}\n>training\n{b}\n" +
        "".join(f">isoform{i}\n{a}{extension}\n" for i, extension in enumerate(extensions)))
    run("index", "-i", "wide-strand.idx", "-k", 63, strand_ref)
    forward = a[100:550] + "A" * 40
    # The weak read borrows one internal anchor and unrelated sequence.
    # Use sequence absent from the reference for its unaligned body.
    unrelated = "".join(random.Random(120).choices("ACGT", k=700))
    weak = a[100:165] + unrelated + "A" * 40
    interrupted_tail = a[100:180] + "A" * 200 + "C" + "A" * 20
    strand_reads = write_fastq(work / "wide-strand.fq",
        [("forward", forward), ("reverse", rc(forward)), ("weak", weak),
         ("interrupted_tail", interrupted_tail)] +
        [(f"training{i}", b[-250:]) for i in range(30)])
    result = work / "wide-strand"
    run("quant", "--long", "-P", "PacBio", "--long-audit", "-i", "wide-strand.idx",
        "-o", result, strand_reads)
    with (result / "long_audit.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert mapped(result) == 33
    for name in ("forward", "reverse"):
        candidates = [r for r in rows if r["read_id"] == name]
        assert len(candidates) == 27, candidates
        assert any(r["target_id"] == "sense" and int(r["sequence_score"]) >= 890
                   for r in candidates), candidates
        assert sum(float(r["assigned_mass"]) for r in candidates if r["target_id"] == "antisense") < 0.01
        assert abs(sum(float(r["assigned_mass"]) for r in candidates) - 1) < 1e-9
    assert [r["target_id"] for r in rows if r["read_id"] == "weak"] == [""]
    assert sum(float(r["assigned_mass"]) for r in rows if r["read_id"] == "interrupted_tail") > 0.99
    check_rejected(result / "novel.fastq", [("weak", weak)])
    assert "insufficient_read_body_support" in (result / "novel.fastq").read_text().splitlines()[0]
    explicit = work / "wide-strand-explicit-threshold"
    run("quant", "--long", "-P", "PacBio", "--threshold", "0.999", "-i", "wide-strand.idx",
        "-o", explicit, strand_reads)
    assert mapped(explicit) == 34

    anchor_rng = random.Random(93)
    anchor_sequence = "".join(anchor_rng.choices("ACGT", k=2000))
    altered_base = next(base for base in "ACGT" if base != anchor_sequence[1000])
    alternate = anchor_sequence[:1000] + altered_base + anchor_sequence[1001:]
    expansion_ref = work / "anchor-expansion.fa"
    expansion_ref.write_text(f">exact\n{anchor_sequence}\n>alternate\n{alternate}\n>training\n{b}\n")
    run("index", "-i", "anchor-expansion.idx", "-k", 63, expansion_ref)
    for mode, training, expected in (
        ("complete", b, {"exact", "alternate"}),
        ("truncated", b[-250:], {"exact"}),
    ):
        query = write_fastq(work / f"anchor-{mode}.fq",
            [("query", anchor_sequence)] + [(f"training{i}", training) for i in range(30)])
        result = work / f"anchor-{mode}"
        run("quant", "--long", "-P", "ONT", "--long-audit",
            "-i", "anchor-expansion.idx", "-o", result, query)
        with (result / "long_audit.tsv").open() as handle:
            candidates = [row for row in csv.DictReader(handle, delimiter="\t") if row["read_id"] == "query"]
        assert {r["target_id"] for r in candidates} == expected, candidates
        assert abs(sum(float(r["assigned_mass"]) for r in candidates) - 1) < 1e-9

    # The alternative has one exact 63-mer block. The source has
    # shorter anchors throughout the read and never an exact 63-mer.
    source = dna(1400)
    noisy_bases = list(source)
    for pos in range(19, len(noisy_bases), 34):
        noisy_bases[pos] = next(base for base in "ACGT" if base != noisy_bases[pos])
    noisy = "".join(noisy_bases)
    decoy = noisy[:180] + dna(len(source) - 180)
    short_anchor_ref = work / "short-anchor-expansion.fa"
    short_anchor_ref.write_text(f">source\n{source}\n>decoy\n{decoy}\n>training\n{b}\n")
    run("index", "-i", "short-anchor-expansion.idx", "-k", 63, short_anchor_ref)
    for mode, training, expected in (
        ("complete", b, {"source", "decoy"}),
        ("truncated", b[-250:], {"decoy"}),
    ):
        query = write_fastq(work / f"short-anchor-{mode}.fq",
            [("query", noisy)] + [(f"training{i}", training) for i in range(30)])
        for platform in ("ONT", "PacBio"):
            result = work / f"short-anchor-{mode}-{platform}"
            quant = run("quant", "--long", "-P", platform, "--long-audit",
                        "-i", "short-anchor-expansion.idx", "-o", result, query)
            if platform == "PacBio":
                used_two_ends = "using calibrated PacBio two-end likelihood" in quant.stderr
                assert used_two_ends == (mode == "complete"), quant.stderr
            with (result / "long_audit.tsv").open() as handle:
                candidates = {r["target_id"]: float(r["assigned_mass"])
                              for r in csv.DictReader(handle, delimiter="\t") if r["read_id"] == "query"}
            platform_expected = {"source", "decoy"} if platform == "PacBio" else expected
            assert candidates.keys() == platform_expected, candidates
            assert abs(sum(candidates.values()) - 1) < 1e-9
            if mode == "complete" or platform == "PacBio":
                assert candidates["source"] > 0.99, candidates
        implicit = work / f"short-anchor-{mode}-implicit"
        run("quant", "--long", "-i", "short-anchor-expansion.idx", "-o", implicit, query)
        assert (implicit / "abundance.tsv").read_bytes() == (
            work / f"short-anchor-{mode}-PacBio" / "abundance.tsv").read_bytes()

    # A 14-kb shared sequence exceeds the old 4,096-anchor limit even
    # without repeated seeds. Both candidates should still be scored.
    anchor_rng = random.Random(93)
    shared = "".join(anchor_rng.choices("ACGT", k=14000))
    anchor_ref = work / "anchor-limit.fa"
    anchor_ref.write_text(f">shared\n{shared}\n>extended\n{shared}{b}\n")
    run("index", "-i", "anchor-limit.idx", "-k", 63, anchor_ref)
    anchor_reads = write_fastq(work / "anchor-limit.fq", [("anchor-limit", shared)])
    result = work / "anchor-limit"
    run("quant", "--long", "-P", "PacBio", "--long-audit", "-i", "anchor-limit.idx",
        "-o", result, anchor_reads)
    with (result / "long_audit.tsv").open() as handle:
        hits = list(csv.DictReader(handle, delimiter="\t"))
    assert {row["target_id"] for row in hits} == {"shared", "extended"}, hits
    assert all(int(row["sequence_score"]) > 27000 for row in hits), hits

    failure = run("quant", "--long", "-P", "PacBio", "--long-reference", reference,
                  "--long-effective-length", "shrunk", "-i", "endpoint.idx",
                  "-o", work / "invalid-pacbio-model-length", endpoint_reads, expected=1)
    assert "uses unit effective lengths" in failure.stderr

    wrong_reference = work / "wrong-reference.fa"
    wrong_reference.write_text(f">short\n{a[:419]}\n>long\n{a[:580]}\n>training\n{b}\n")
    failure = run("quant", "--long", "-P", "ONT", "--long-reference", wrong_reference,
                  "-i", "endpoint.idx", "-o", work / "invalid-reference",
                  endpoint_reads, expected=1)
    assert "reference length mismatch: short" in failure.stderr

    fasta = work / "reads.fa"
    fasta.write_text(f">mapped\n{a[:200]}\n>no_quality\n{'N' * 63}\n")
    quant_fasta = work / "quant-fasta"
    run("quant", "--long", "-P", "ont", "-i", "ref.idx", "-o", quant_fasta, fasta)
    assert mapped(quant_fasta) == 1
    assert (quant_fasta / "novel.fastq").read_text().splitlines() == [
        "@no_quality unmapped", "N" * 63, "+", "!" * 63
    ]


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(f"Usage: {sys.argv[0]} path/to/kallisto")
    with tempfile.TemporaryDirectory(prefix="kallisto-long-tests-") as directory:
        main(Path(sys.argv[1]).resolve(), Path(directory))
    print("Long-read regression checks passed.")
