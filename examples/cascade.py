"""Give each output of a noisy NAND its own downstream NAND."""

from itertools import product

from gravity_computer import cascade, encode


def main():
    print(" a b c d | left right | supplied   history   terminals   residual")
    for bits in product((0, 1), repeat=4):
        pulses = [encode(bit, gain=0.90, leak=-0.05) for bit in bits]
        run = cascade(*pulses)
        bill = run.audit(dict(zip("abcd", pulses)))
        row = " ".join(map(str, bits))
        print(f" {row} |   {run.read('left')}     {run.read('right')}   |"
              f" {bill.supplied:8.6f}  {bill.history:8.6f}  {bill.outputs:9.6f}"
              f"   {bill.residual:+.1e}")


if __name__ == "__main__":
    main()
