r"""
Compare two issm_matcher builds on the same generated test cases.

1) Run a matcher on every case and keep its outputs:
     python compare_matcher.py run --matcher ..\..\..\..\tools\issm_matcher.exe --out out_original
     python compare_matcher.py run --matcher ../target/release/issm_matcher --out out_rust
2) Compare the two output folders:
     python compare_matcher.py diff out_original out_rust

Only the Python standard library is used.
"""
import argparse
import gzip
import json
import os
import random
import subprocess
import sys

def rc(s):
    return s[::-1].translate(str.maketrans("ACGTRYKMSWBDHVNacgt", "TGCAYRMKSWVHDBNtgca"))

def mutate(seq, positions, rnd):
    s = list(seq)
    for p in positions:
        s[p] = rnd.choice([b for b in "ACGT" if b != s[p]])
    return "".join(s)

def background(rnd, n):
    # low-complexity-free random background
    return "".join(rnd.choice("ACGT") for _ in range(n))

def fastq(records):
    return "".join(f"@{rid}{(' ' + desc) if desc else ''}\n{seq}\n+\n{'I' * len(seq)}\n" for rid, desc, seq in records)

def build_cases():
    rnd = random.Random(20261214)
    P = "ACGTTGCAGTGACCTGAGGA"  # 20 bp, concrete bases
    cases = []

    # 1) mismatch budget: reads with 0..5 mismatches, many thresholds
    recs = []
    for k in range(6):
        for rep in range(3):
            pos = rnd.sample(range(20), k)
            recs.append((f"mm{k}_fwd_{rep}", "", background(rnd, 30) + mutate(P, pos, rnd) + background(rnd, 30)))
            recs.append((f"mm{k}_rc_{rep}", "", background(rnd, 30) + rc(mutate(P, pos, rnd)) + background(rnd, 30)))
    for thr in ["100", "99", "96", "95.5", "95", "94", "93", "92.5", "92", "90", "87.5", "85", "80", "75", "70", "50"]:
        cases.append({"name": f"budget_thr{thr}", "format": "fastq", "threshold": thr,
                      "probes": f">P\n{P}\n", "input": fastq(recs), "ext": ".fastq"})

    # 2) ambiguous / special bases in reads
    recs = [
        ("readN_mid", "", "TTTTT" + P[:10] + "N" + P[11:] + "TTTTT"),
        ("readR_atA", "", "TTTTT" + P[:7] + "R" + P[8:] + "TTTTT"),
        ("lower", "", "ttttt" + P.lower() + "ttttt"),
        ("readU", "", "TTTTT" + P.replace("T", "U") + "TTTTT"),
        ("dash", "", "TTTTT" + P[:10] + "-" + P[11:] + "TTTTT"),
    ]
    for thr in ["100", "95"]:
        cases.append({"name": f"readbases_thr{thr}", "format": "fastq", "threshold": thr,
                      "probes": f">P\n{P}\n", "input": fastq(recs), "ext": ".fastq"})

    # 3) indels, overhangs, short reads
    recs = [
        ("del1", "", "GGGGG" + P[:10] + P[11:] + "GGGGG"),
        ("ins1", "", "GGGGG" + P[:10] + "T" + P[10:] + "GGGGG"),
        ("overhang_left1", "", P[1:] + "GGGGGGGGGG"),
        ("overhang_right1", "", "GGGGGGGGGG" + P[:-1]),
        ("short19", "", P[:19]),
        ("exact_len", "", P),
        ("empty", "", ""),
    ]
    for thr in ["100", "95", "90"]:
        cases.append({"name": f"edges_thr{thr}", "format": "fastq", "threshold": thr,
                      "probes": f">P\n{P}\n", "input": fastq(recs), "ext": ".fastq"})

    # 4) IUPAC probes, several probes, multi-hit reads, ids with descriptions
    probes = ">deg_N\nACGTNGCAGT\n>deg_RY\nACRTYGCAGT\n>second probe name\nTGACCTGAGGA\n>never\nCCCCCCCCCCCC\n"
    recs = [
        ("multi", "desc text here", "AA" + P + "AA"),
        ("degA", "x=1", "AAACGTAGCAGTAA"),
        ("degRY_ok", "", "AAACATTGCAGTAA"),
        ("degRY_bad", "", "AAACCTTGCAGTAA"),
        ("dup", "", "AA" + P + "AA"),
        ("dup", "", "AA" + P + "AA"),
    ]
    for thr in ["100", "90"]:
        cases.append({"name": f"probes_thr{thr}", "format": "fastq", "threshold": thr,
                      "probes": probes, "input": fastq(recs), "ext": ".fastq"})

    # 5) FASTA: multi-line, probe across line break, gz
    fa = (">seq1 some description\n" + "GGGGGGGGGG" + P[:8] + "\n" + P[8:] + "GGGGG\n"
          ">seq2\n" + rc(P) + "\n>seq3\nTTTTTTTTTTTTTTTTTTTT\n")
    cases.append({"name": "fasta_multiline", "format": "fasta", "threshold": "100",
                  "probes": f">P\n{P}\n", "input": fa, "ext": ".fasta"})
    cases.append({"name": "fasta_gz", "format": "fasta", "threshold": "95",
                  "probes": f">P\n{P}\n", "input": fa, "ext": ".fasta.gz"})

    # 6) gz FASTQ, larger random set (performance / progress lines)
    recs = []
    for i in range(50000):
        s = background(rnd, 150)
        if i % 97 == 0:
            s = s[:60] + mutate(P, rnd.sample(range(20), rnd.randint(0, 3)), rnd) + s[80:]
        if i % 89 == 0:
            s = s[:60] + rc(mutate(P, rnd.sample(range(20), rnd.randint(0, 3)), rnd)) + s[80:]
        recs.append((f"big{i}", "", s))
    for thr in ["100", "90"]:
        cases.append({"name": f"big_gz_thr{thr}", "format": "fastq", "threshold": thr,
                      "probes": f">P\n{P}\n", "input": fastq(recs), "ext": ".fastq.gz"})
    return cases

def write_input(path, text):
    if path.endswith(".gz"):
        with gzip.open(path, "wt", newline="\n") as f:
            f.write(text)
    else:
        with open(path, "w", newline="\n") as f:
            f.write(text)

def cmd_run(args):
    os.makedirs(args.out, exist_ok=True)
    summary = {}
    for case in build_cases():
        d = os.path.join(args.out, case["name"])
        os.makedirs(d, exist_ok=True)
        inp = os.path.join(d, "input" + case["ext"])
        probes = os.path.join(d, "probes.fasta")
        write_input(inp, case["input"])
        with open(probes, "w", newline="\n") as f:
            f.write(case["probes"])
        cmd = [args.matcher, "--input", inp, "--probes", probes,
               "--result", os.path.join(d, "result.txt"),
               "--matched-fasta", os.path.join(d, "matched.fasta"),
               "--format", case["format"], "--threshold", str(float(case["threshold"])),
               "--threads", "2", "--batch-size", "20000"]
        p = subprocess.run(cmd, capture_output=True, text=True)
        with open(os.path.join(d, "stderr.txt"), "w", newline="\n") as f:
            f.write(p.stderr)
        summary[case["name"]] = p.returncode
        print(f"{case['name']:<22} rc={p.returncode}")
    # error handling checks
    for name, extra in [("err_thr0", ["--threshold", "0"]), ("err_thr101", ["--threshold", "101"]),
                        ("err_noformat", None), ("help", ["--help"])]:
        d = os.path.join(args.out, name)
        os.makedirs(d, exist_ok=True)
        if name == "help":
            cmd = [args.matcher, "--help"]
        elif name == "err_noformat":
            open(os.path.join(d, "input.txt"), "w").write("@a\nACGT\n+\nIIII\n")
            open(os.path.join(d, "probes.fasta"), "w").write(">P\nACGT\n")
            cmd = [args.matcher, "--input", os.path.join(d, "input.txt"), "--probes", os.path.join(d, "probes.fasta"),
                   "--result", os.path.join(d, "result.txt"), "--matched-fasta", os.path.join(d, "m.fasta")]
        else:
            open(os.path.join(d, "input.fastq"), "w").write("@a\nACGT\n+\nIIII\n")
            open(os.path.join(d, "probes.fasta"), "w").write(">P\nACGT\n")
            cmd = [args.matcher, "--input", os.path.join(d, "input.fastq"), "--probes", os.path.join(d, "probes.fasta"),
                   "--result", os.path.join(d, "result.txt"), "--matched-fasta", os.path.join(d, "m.fasta"),
                   "--format", "fastq"] + extra
        p = subprocess.run(cmd, capture_output=True, text=True)
        with open(os.path.join(d, "stdout_stderr.txt"), "w", newline="\n") as f:
            f.write(f"rc={p.returncode}\n--- stdout\n{p.stdout}\n--- stderr\n{p.stderr}")
        summary[name] = p.returncode
    with open(os.path.join(args.out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("done:", args.out)

def read(path):
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read().replace("\r\n", "\n")

def cmd_diff(args):
    bad = 0
    for name in sorted(os.listdir(args.a)):
        da, db = os.path.join(args.a, name), os.path.join(args.b, name)
        if not os.path.isdir(da):
            continue
        for fn in ("result.txt", "matched.fasta"):
            ta, tb = read(os.path.join(da, fn)), read(os.path.join(db, fn))
            if ta != tb:
                bad += 1
                print(f"DIFF {name}/{fn}")
                la = (ta or "<missing>").splitlines()
                lb = (tb or "<missing>").splitlines()
                for i in range(max(len(la), len(lb))):
                    x = la[i] if i < len(la) else "<none>"
                    y = lb[i] if i < len(lb) else "<none>"
                    if x != y:
                        print(f"   line {i+1}:\n     A: {x}\n     B: {y}")
                        if args.brief:
                            break
    print("identical" if bad == 0 else f"{bad} file(s) differ")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run"); r.add_argument("--matcher", required=True); r.add_argument("--out", required=True)
    d = sub.add_parser("diff"); d.add_argument("a"); d.add_argument("b"); d.add_argument("--brief", action="store_true")
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_diff(a)
