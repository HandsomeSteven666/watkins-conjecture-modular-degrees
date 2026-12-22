"""Offline verification for Watkins.tex (Python 3.9+).

Default: test both original ecdata files and the accompanying two-descent
tables. With --gp PATH, recompute the two-descents in PARI/GP and compare
each Selmer dimension with its archived value. With --write DIR as well,
save fresh two-descent tables to a separate directory.
"""
import argparse
import csv
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from json import loads
from math import isqrt, prod
from pathlib import Path
from subprocess import PIPE, run

ROOT = Path(__file__).resolve().parent
INPUTS = {
    "00000-09999": (
        "b42836e901ac75874d13207faef0bdc47a3799571937b1099df56c57897e8040",
        "685d83585da44bb0e51af102eb408591083d0a39092d372815903e860cc74034",
    ),
    "10000-19999": (
        "106e732f582ea1b11fc284af1a223542b241d77376c47b90ed9f4f1a08a7d014",
        "abf886e6c4004f9ca837f5ff5347c180ee57816a4be99747443acd29f969a1a1",
    ),
}
HEADER = ["label", "lower", "upper", "cassels"]


def valuation(n):
    if n == 0:
        raise ValueError("A nonzero integer is required")
    return (n & -n).bit_length() - 1


def discriminant(model):
    a1, a2, a3, a4, a6 = model
    b2, b4, b6 = a1*a1 + 4*a2, 2*a4 + a1*a3, a3*a3 + 4*a6
    b8 = (b2*b6 - b4*b4) // 4
    return -b2*b2*b8 - 8*b4**3 - 27*b6*b6 + 9*b2*b4*b6


def has_local_root(coefficients, prime):
    """Decide whether a separable monic integral cubic has a root in Q_p.

    All roots in Q_p are integral. At each step keep the primitive
    polynomial on a residue disk. A simple root mod p lifts. An infinite
    nested sequence of disks would contain a root by compactness, and a
    separable root becomes simple after finitely many such substitutions.
    """
    pending = [coefficients]
    while pending:
        a, b, c, d = pending.pop()
        for r in range(prime):
            value = ((a*r + b)*r + c)*r + d
            if value % prime:
                continue
            derivative = 3*a*r*r + 2*b*r + c
            if derivative % prime or value == 0:
                return True
            shifted = (prime**3*a, prime**2*(3*a*r + b), prime*derivative, value)
            while all(k % prime == 0 for k in shifted):
                shifted = tuple(k // prime for k in shifted)
            pending.append(shifted)
    return False


def extra_at_odd_primes(model, delta, n, primes, exponents):
    """Increase in the lower bound of the local two-torsion corollary."""
    a1, a2, a3, a4, a6 = model
    b2, b4, b6 = a1*a1 + 4*a2, 2*a4 + a1*a3, a3*a3 + 4*a6
    extra = 0
    for p, e in zip(primes, exponents):
        if p == 2:
            continue
        # A multiplicative place has a fixed point on the toric line.
        # At an additive place, first test for one rational root.
        if n % (p*p) == 0:
            if not has_local_root((1, b2, 8*b4, 16*b6), p):
                continue
            extra += 1
        # Given one root, the other two split exactly for square discriminant.
        unit = delta // (p**e)
        if e % 2 == 0 and pow(unit, (p-1)//2, p) == 1:
            extra += 1
    return extra


def check_split_type(model, delta, n, label, distribution):
    """Test the split local classification for v_2(j) > 0."""
    a = valuation(n)
    if a < 5:
        return
    d = valuation(delta)
    if d % 2 or (delta >> d) % 8 != 1:
        return
    a1, a2, a3, a4, a6 = model
    b2, b4, b6 = a1*a1 + 4*a2, 2*a4 + a1*a3, a3*a3 + 4*a6
    c4 = b2*b2 - 24*b4
    j_order = 3*valuation(c4) - d if c4 else float("inf")
    if j_order <= 0:
        return
    # X = 4x at a nonzero point of order two. The discriminant square
    # test above makes one rational root equivalent to complete splitting.
    if not has_local_root((1, b2, 8*b4, 16*b6), 2):
        return
    data = (a, d, j_order)
    if data not in {(5, 6, 6), (6, 12, 6), (6, 14, 4), (6, 16, 2)}:
        raise ValueError(f"Unexpected split dyadic type for {label}: {data}")
    distribution[data] += 1


def nonsplit_multiplicative(model, p):
    """For multiplicative reduction and p > 3 use the -c6 square test."""
    a1, a2, a3, a4, a6 = model
    b2, b4, b6 = a1*a1 + 4*a2, 2*a4 + a1*a3, a3*a3 + 4*a6
    minus_c6 = b2**3 - 36*b2*b4 + 216*b6
    if p <= 3 or minus_c6 % p == 0:
        raise ValueError("Expected multiplicative reduction at a prime > 3")
    return pow(minus_c6, (p-1)//2, p) == p-1


def classify(n, a1, delta, primes, delta_exponents):
    if delta > 0 and isqrt(delta)**2 == delta:
        return "cyclic, additive" if n % 4 == 0 else "cyclic, semistable"
    if n % 4 == 0:
        return "additive"
    if a1 % 2 == 0:
        if n % 2 == 0:
            raise ValueError("Unexpected additive model")
        return "supersingular"
    k = valuation(delta)
    if k % 2 == 1:
        if all(n % (p*p) == 0 or e % 2 == 1
               for p, e in zip(primes, delta_exponents)):
            return "ramified mult., Allen 1.2"
        return "ramified mult., other odd primes"
    if (delta >> k) % 4 == 3:
        return "ramified mult., even at 2" if k else "ramified good ordinary"
    return "unramified ordinary or mult."


def selmer_batch(executable, models):
    """Return (rank lower bound, upper bound, Cassels correction) from GP."""
    commands = [
        "calc(i,a)={my(r=ellrank(ellinit(a)));print([i,r[1],r[2],r[3]])};",
    ]
    for i, model in enumerate(models):
        if len(model) != 5 or not all(type(x) is int for x in model):
            raise ValueError("Expected five Weierstrass coefficients in Z")
        commands.append(f"calc({i},{model})")
    commands.append("quit")
    result = run([str(executable), "-f", "-q", "-s", "64M"],
                 input="\n".join(commands)+"\n", text=True,
                 stdout=PIPE, stderr=PIPE, check=True)
    rows = result.stdout.splitlines()
    if len(rows) != len(models):
        raise RuntimeError(f"GP returned {len(rows)} of {len(models)} rows. "
                           f"First diagnostics follow.\n{result.stderr[:1500]}")
    parsed = []
    for i, row in enumerate(rows):
        j, low, high, correction = loads(row)
        if (j != i or not 0 <= low <= high or correction < 0
                or correction % 2):
            raise ValueError(f"Unexpected output from GP {row}")
        parsed.append((low, high, correction))
    return parsed


def test_selmer(executable, records, file_id, output):
    """Substitute the actual 2-descent output for the rank on odd-torsion rows."""
    batch_size = 256
    batches = [records[i:i+batch_size] for i in range(0, len(records), batch_size)]

    name = "descent-" + file_id + ".csv"
    with (ROOT / name).open(encoding="ascii", newline="") as fh:
        rows = csv.reader(fh)
        if next(rows) != HEADER:
            raise ValueError(f"Bad header in {name}")
        archive = [(label, int(l), int(h), int(c)) for label, l, h, c in rows]
    if [x[0] for x in archive] != [record[0] for record in records]:
        raise ValueError("Inconsistent ordering in the 2-descent table")
    by_label = {label: (l, h, c) for label, l, h, c in archive}
    if len(by_label) != len(records):
        raise ValueError("Duplicate labels")
    fresh = []

    def descend(batch):
        if executable is None:
            return [by_label[r[0]] for r in batch]
        return selmer_batch(executable, [r[1] for r in batch])

    stats, examples, gaps = Counter(), {}, Counter()
    distribution = Counter()
    digest = sha256()
    failed = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for batch, results in zip(batches, pool.map(descend, batches)):
            for record, (low, high, correction) in zip(batch, results):
                label, _, rank, gap, conductor, degree, extra = record
                if not 0 <= low <= rank <= high or correction < 0 or correction % 2:
                    raise ValueError(f"Rank disagreement for {label}")
                # For odd torsion the GP upper bound equals Sel_2 dimension
                # less the rank of the Cassels pairing. See ellrank docs.
                selmer = high + correction
                _, old_high, old_c = by_label[label]
                if selmer != old_high + old_c:
                    raise ValueError(f"Selmer dimension disagreement for {label}")
                if output:
                    fresh.append([label, low, high, correction])
                excess = selmer - rank
                digest.update(f"{label} {selmer}\n".encode("ascii"))
                distribution[excess] += 1
                remaining = gap - excess
                gaps[remaining] += 1
                stats["above_rank"] += excess > 0
                stats["exact"] += remaining == 0
                stats["exact_above"] += remaining == 0 and excess > 0
                stats["exact_additive"] += remaining == 0 and conductor % 4 == 0
                stats["exact_above_additive"] += (remaining == 0 and excess > 0
                                                  and conductor % 4 == 0)
                if excess > 0 and remaining == 0:
                    examples.setdefault(valuation(conductor),
                                        (label, rank, selmer, degree))
                stats["below"] += remaining < 0
                stats["local_stronger"] += extra > 0
                stats["local_exact"] += remaining == extra
                stats["local_below"] += remaining < extra
                if remaining < extra:
                    failed.append(label)
    print(f"Selmer comparison on {len(records)} rows with odd torsion order")
    print("Above rank:", stats["above_rank"], "Equal to bound:", stats["exact"],
          "Equal above rank:", stats["exact_above"],
          "Equal with 4|N:", stats["exact_additive"], "Below:", stats["below"])
    print("Odd-prime corollary, improved:", stats["local_stronger"],
          "Equal:", stats["local_exact"], "Below:", stats["local_below"])
    print("Equalities in the Selmer bound with s > rank and 4|N:",
          stats["exact_above_additive"])
    print("Excess of Selmer dimension over rank:", dict(sorted(distribution.items())))
    print("Excess of valuation over Selmer bound:", dict(sorted(gaps.items())))
    print("First equality above rank by v_2(N) (label, rank, Selmer dim, degree)")
    for a, ex in sorted(examples.items()):
        print(a, ex)
    print("SHA-256 of label and Selmer dimension lines:", digest.hexdigest())
    if digest.hexdigest() != INPUTS[file_id][1]:
        raise ValueError(f"Unexpected Selmer digest for {file_id}")
    if output:
        output.mkdir(exist_ok=True, parents=True)
        with (output / name).open("x", encoding="ascii", newline="") as fh:
            writer = csv.writer(fh, lineterminator="\n")
            writer.writerow(HEADER)
            writer.writerows(fresh)
    if failed:
        raise SystemExit(f"Selmer bound failed: {failed}")


def check_file(args, file_id):
    print("Input:", file_id)
    expected = INPUTS[file_id][0]
    data = (ROOT / "ecdata" / ("curvedata." + file_id)).read_bytes()
    digest = sha256(data).hexdigest()
    if digest != expected:
        raise ValueError(f"Data differ from the reference file, SHA-256 {digest}")
    counts = defaultdict(Counter)
    examples, failures, strengthened_failures = {}, [], []
    total = 0
    geometric = Counter()
    odd_records = []
    split_types, split_odd_torsion = Counter(), Counter()
    exceptions, fourp_checks = [], []
    for row in data.decode("ascii").splitlines():
        total += 1
        a = row.split()
        n, r, degree, torsion = (int(a[i]) for i in (9, 31, 47, 35))
        if valuation(degree) < r:
            failures.append(a[0])
        model = loads(a[10])
        delta = discriminant(model)
        if n % 32 == 0:
            check_split_type(model, delta, n, a[0], split_types)
            if torsion % 2:
                check_split_type(model, delta, n, a[0], split_odd_torsion)
        if not torsion % 2:
            continue
        primes, exponents = loads(a[20]), loads(a[26])
        if (delta != int(a[16])*int(a[17]) or len(primes) != len(exponents)
                or abs(delta) != prod(p**e for p, e in zip(primes, exponents))
                or n != prod(p**e for p, e in zip(primes, loads(a[25])))):
            raise ValueError(f"Data layout mismatch for {a[0]}")
        if n % 4 == 0:
            u = len(primes) - 1
            bound = u + 2 * (n % 8 == 0)
            geometric["all"] += 1
            if valuation(degree) < bound:
                raise ValueError(f"Normalizer bound failed for {a[0]}")
            if r <= bound:
                geometric["normalizer"] += 1
            fourp = (len(primes) == 2 and primes[1] > 3
                     and n == 4 * primes[1])
            covered = r <= bound
            if fourp:
                p = primes[1]
                nonsplit = nonsplit_multiplicative(model, p)
                if nonsplit != (loads(a[24])[1] == 1):
                    raise ValueError(f"Local sign mismatch for {a[0]}")
                if nonsplit and r > 0:
                    geometric["positive_nonsplit"] += 1
                    if degree % 4:
                        raise ValueError(f"4p bound failed for {a[0]}")
                    if bound < r <= 2:
                        geometric["fourp_extra"] += 1
                        fourp_checks.append(a[0])
                        covered = True
            if not covered:
                exceptions.append(a[0])
        group = classify(n, model[0], delta, primes, exponents)
        gap = valuation(degree) - r - len(primes) + 1 + int(n % 4 == 0)
        extra = extra_at_odd_primes(model, delta, n, primes, exponents)
        odd_records.append((a[0], model, r, gap, n, degree, extra))
        if gap < 0:
            strengthened_failures.append(a[0])
        counts[group]["rows"] += 1
        counts[group]["equal"] += gap == 0
        counts[group]["below"] += gap < 0
        if r > 0 and gap == 0:
            examples.setdefault(group, (a[0], r, degree, delta))
    print(f"{total} curve rows, {len(failures)} violations of Watkins's rank bound")
    print("No rational 2-torsion: testing rank + omega(N) - 1 - [4 divides N]")
    print("Rows:", sum(v["rows"] for v in counts.values()),
          "Equal:", sum(v["equal"] for v in counts.values()),
          "Below:", len(strengthened_failures))
    print(f"{'Dyadic or image class':36} {'Rows':>6} {'Equal':>6} {'Below':>6}")
    for k, v in sorted(counts.items()):
        print(f"{k:36} {v['rows']:6} {v['equal']:6} {v['below']:6}")
    print("First positive rank equality by class (label, rank, degree, discriminant)")
    for k, v in sorted(examples.items()):
        print(k, v)
    print("Geometric tests for additive curves at 2 with no rational 2-torsion")
    print(dict(geometric))
    print("Split dyadic types (conductor, discriminant, j valuations)")
    print("All torsion orders:", dict(sorted(split_types.items())))
    print("Odd torsion order:", dict(sorted(split_odd_torsion.items())))
    print("Extra rows from the 4p argument:", " ".join(fourp_checks))
    print("Beyond the two geometric tests:", len(exceptions), " ".join(exceptions))
    if failures:
        raise SystemExit(f"Check the following labels: {failures}")
    if strengthened_failures:
        raise SystemExit(f"Strengthened rank bound failed: {strengthened_failures}")
    test_selmer(args.gp, odd_records, file_id, args.write)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", type=Path, help="PARI/GP executable")
    parser.add_argument("--write", type=Path, help="new output directory")
    parser.add_argument("--range", choices=INPUTS, help="select only this interval")
    args = parser.parse_args()
    if args.write and not args.gp:
        parser.error("--write requires --gp")
    for file_id in INPUTS:
        if args.range is None or args.range == file_id:
            check_file(args, file_id)


if __name__ == "__main__":
    main()
