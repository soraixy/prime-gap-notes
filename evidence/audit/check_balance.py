"""Reassemble the original-price A.193 inequality from frozen outward inputs.

This is an arithmetic verifier. It does not regenerate the integrations or
certify the underlying analytic or floating-point error arguments.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
PDF = "779280bbbbdc387b28b7aa933ca86c571022e701741b614d5c46d4bc7c62f228"
BANDS = list(range(40, 561, 20))


def load(name):
    return json.loads((ROOT / name).read_text(encoding="utf-8"), parse_float=F)


def records(name):
    with (ROOT / name).open(encoding="utf-8") as stream:
        for row in stream:
            yield json.loads(row, parse_float=F)


def digest(d):
    raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
    return sha256(raw).hexdigest()


def root_up(x, digits=35):
    """Strict rational upper bound, also if x is a perfect square."""
    assert x >= 0
    scale = 10**digits
    y = x * scale**2
    h = isqrt(y.numerator // y.denominator)
    assert h*h <= y < (h+1)**2
    return F(h+1, scale)


def interval(d, name):
    lo, hi = d[name]
    assert type(lo) is type(hi) is int and lo <= hi and d["scale"] > 0
    return F(lo, d["scale"]), F(hi, d["scale"])


def a75():
    d = load("a74.json")
    a, b = d["full"], d["direct"]
    tf = interval(a, "TF")[1]
    tu = interval(a, "TU")[1]
    c = interval(a, "Cstar")[0]
    i_f = interval(b, "IF")[1]
    i_u = interval(b, "IU")[1]
    assert 0 < d["price"][0] <= d["price"][1] and d["price_scale"] == 10**27
    lo = F(d["price"][0], d["price_scale"])
    # A.73: all square roots are rounded up on the 10^-28 grid.
    eps = F("1.6e-7")
    df = eps * root_up(F(".1352") * i_f, 28)
    du = eps * root_up(F(".112485") * i_u, 28)
    fee = (2*eps*root_up(tf*tu, 28) + 2*df*root_up(tu, 28)
           + 2*du*root_up(tf+tu-c, 28) + 2*df*du + du**2)
    return lo - fee


def early_masses():
    d = load("a103.json")
    assert d["source_sha256"] == PDF
    commit = d["input_commitment"]
    assert commit == "035207012ab74a7475025f6bb19b6e77b04d7a033551f8cf989e62e4c48b290a"
    for section in ("old", "cutoffs", "tails"):
        assert set(map(int, d[section])) == set(BANDS)
    by_key = {}
    for item in records("a103-pairs.jsonl"):
        sig = item.pop("sha")
        assert digest(dict(item, manifest=commit)) == sig
        band, i, j, n = item["indices"]
        assert n == d["cutoffs"][str(band)] and 0 < n <= d["old"][str(band)]
        key = band, i, j
        assert key not in by_key
        bounds = item["bounds"]
        assert len(bounds) == 3
        for lo, hi in bounds:
            assert type(lo) is type(hi) is int and lo <= hi
        by_key[key] = bounds
    expect = {(b, i, j) for b in BANDS
              for i, j in combinations_with_replacement(range(10), 2)}
    assert len(by_key) == 1485 and set(by_key) == expect
    print("A.103: 27 bands x 55 pairs = 1,485 verified records; A.104 uses the first 3 bands.")

    def join(tag, selected):
        q = d[tag]
        assert selected == q["bands"] and q["scale"] == 10**27
        totals = [[0, 0] for _ in range(3)]
        for (b, i, j), bounds in by_key.items():
            if b in selected:
                for k, (lo, hi) in enumerate(bounds):
                    factor = 1 + int(i != j)
                    totals[k][0] += factor * lo
                    totals[k][1] += factor * hi
        assert totals == q["finite"]
        # Tail bounds are stored in units of 10^-18 at the original cutoffs.
        extra = [F("2.68e-14"), F("7.93e-14"), 2*(F("2.68e-14")+F("7.93e-14"))]
        for b in map(str, selected):
            assert len(d["tails"][b]) == 3 and min(d["tails"][b]) >= 0
            for k, bound in enumerate(d["tails"][b]):
                extra[k] += F(bound, 10**18) * F(d["old"][b], d["cutoffs"][b])**34
        values = [F(t[1], q["scale"]) + e for t, e in zip(totals, extra)]
        assert values == list(map(F, q["upper"])) and min(values) > 0
        return values

    return join("A103", BANDS), join("A104", BANDS[:3])


def late_masses():
    d = load("a116.json")
    assert set(d["bands"]) == {str(b) for b in BANDS[3:]}
    up = [F(0), F(0)]
    for row in d["bands"].values():
        assert len(row["lower"]) == len(row["upper"]) == 2
        for j in range(2):
            assert row["lower"][j] <= row["upper"][j] and row["scale"] > 0
            up[j] += F(row["upper"][j], row["scale"])
    for j in range(2):
        assert 0 <= up[j] <= F(d["upper_wrapped"][j], d["scale"])
    # Stored masses are scaled by 10^6; take the erasure correction before unscaling.
    values = [(root_up(z)+f*n*F("6e-5"))**2 / 10**6
              for z, f, n in zip(up, (F("1.333"), F("1.597")), (1, 2))]
    assert values[0] < F("125e-6") and values[1] < F(".16e-6")
    print("A.116: 24/24 late bands, both corrected upper bounds within budget.")
    return values


def a117():
    (m, n, k), (b_f, b_u, _) = early_masses()
    late = late_masses()
    return (F("11.536624")*m + F("42.204929")*n + F("14.21279")*k
            + 2*(root_up(m*late[0]) + root_up(n*late[1]))
            + 2*(F("1.78")*root_up(b_f) + F(".25")*root_up(b_u)))


def a180():
    d = load("a179.json")
    assert d["source_sha256"] == PDF
    assert d["input_commitment"] == "1a9717115de9f91b371effdd88a8b0d5a56c7a9db3efd075eda7d56fe4b6877f"
    assert len(d["cutoffs"]) == 55 and min(d["cutoffs"]) >= 0
    wanted = {(i, j, h)
              for (i, j), n in zip(combinations_with_replacement(range(1, 11), 2), d["cutoffs"])
              for h in range(n)}
    assert len(wanted) == d["mode_count"] == 2506
    center = [F(0), F(0)]
    for item in records("a179-modes.jsonl"):
        key = tuple(item["mode"])
        assert key in wanted
        wanted.remove(key)
        g = item["guards"]
        assert 0 <= g["mass"] * (1+F("1e-11")) < 2
        assert 0 <= g["atoms"] * (1+F("1e-11")) < 1
        assert len(g["jets"]) == 8 and all(0 <= t < 1 for t in g["jets"])
        for j, name in enumerate(("principal", "alias")):
            # Decode the recorded binary64 bit pattern, then add exactly.
            x = float.fromhex(item[name])
            assert x.hex() == item[name]
            center[j] += F(x)
    assert not wanted and center == list(map(F, d["finite_center"]))
    tail = F(d["omission_upper"])
    assert 0 <= tail < F("119.932e-6")
    # Projection and arithmetic allowances are external inputs.
    upper = sum(center) + tail + F(8+12, 10**6)
    assert upper == F(d["exact_upper"])
    print("A.179: 2,506/2,506 unique selected modes; guards and exact dyadic centers passed.")
    return upper


def main():
    j, fee, trace = a75(), a117(), a180()
    assert j > F(".99847577925257")
    assert fee < F(".000579832459068")
    assert trace < F(".997809899992682")
    assert F(".99847577925257")-F(".000579832459068")-F(".997809899992682") == F(".000086046800820")
    score = j - fee - trace
    ticks = (score.numerator * 10**18) // score.denominator
    assert ticks == 86046800824544 and score > F(".00007677")
    print("A.75 > 0.99847577925257; A.117 < 0.000579832459068; A.180 < 0.997809899992682")
    print(f"A.193 original-price lower endpoint, rounded down: 0.{ticks:018d}")
    print("Finite certificate arithmetic only; analytic hypotheses and error inputs remain.")


if __name__ == "__main__":
    main()
