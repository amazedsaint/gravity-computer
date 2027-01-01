"""Run with python -m examples.parametric. Only the outer reader decodes signs."""
from gravity_computer.parametric import TWO, THREE, switch, add


def digits(n,width):
    return [(-1)**((n>>i)&1) for i in range(width)]


def run():
    for name,stages in (("Two stages",TWO),("Three stages",THREE)):
        print(name)
        for i in range(4):
            x,y=digits(i,2)[::-1]
            gate=switch(x,y,stages=stages)
            print(f"{i:02b}",*(f"{v:+.9f}" for v in gate.children))
        total=add(digits(5,4),digits(3,4),stages=stages)
        print("5 + 3 =",sum((s.real<0)<<j for j,s in enumerate(total.fields)),
              "using",total.gates,"gates and",total.consumed_ones,"one inputs")


if __name__=="__main__":
    run()
