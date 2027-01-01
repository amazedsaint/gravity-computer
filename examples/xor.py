"""Four NAND gates. Both outputs of the first gate get used."""

from itertools import product

from gravity_computer import encode, xor


def main():
    print("a b | xor | final rail amplitudes")
    for a, b in product((0, 1), repeat=2):
        run = xor(encode(a, leak=0.05), encode(b, leak=-0.04))
        run.audit()
        p = run.output("xor")
        print(f"{a} {b} |  {p.read()}  | ({p.zero:.10g}, {p.one:.10g})")


if __name__ == "__main__":
    main()
