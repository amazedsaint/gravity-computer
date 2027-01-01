"""Plot the archived launch geometry and ray diagnostics with Matplotlib."""
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
INK, SEA, CLAY = "#153845", "#006c70", "#ae4625"


def main():
    row = json.loads((ROOT/"results/adaptive.json").read_text())["a32"]["rows"]["00"]
    samples = row["samples"]
    t = [s["t"] for s in samples]
    fitted = [s["surface"] for s in samples[1:]]
    assert all(m["status"]=="candidate" for m in fitted)
    rays = row["rays"]
    closest = [.5]+[min(rays[str(x)][k]["min_radius"] for k in ("left","right")) for x in t[1:]]
    entry = min(rays["0.5"][k]["first_hit"] for k in ("left","right"))
    mpl.rcParams.update({"font.size":8,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":INK,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.6,
                         "ytick.major.size":0,"xtick.major.size":2,
                         "svg.hashsalt":"adaptive","pdf.fonttype":42})
    fig,ax = plt.subplots(figsize=(5.55,2.72))
    fig.subplots_adjust(left=.12,right=.975,top=.83,bottom=.2)
    ax.set(xlim=(-.006,.513),ylim=(.342,.545),xticks=[0,.0625,.125,.1875,.25,.375,.5],
           yticks=[.35,.375,.4,.45,.5],xlabel="Coordinate time",ylabel="Coordinate radius")
    ax.set_xticklabels(["0",".0625",".125",".1875",".25",".375",".5"])
    ax.grid(axis="y",color="#cfdadf",lw=.5,zorder=0)
    ax.set_axisbelow(True)
    ax.axhline(.375,color=INK,lw=.8,ls=(0,(3,3)))
    ax.text(.005,.381,"Fixed sphere",fontsize=7.4)
    lo,hi = [[m[key] for m in fitted] for key in ("r_min","r_max")]
    ax.fill_between(t[1:],lo,hi,color=SEA,alpha=.16)
    band = ax.vlines(t[1:],lo,hi,color=SEA,lw=3,label="Fitted radius range")
    line, = ax.plot(t,closest,color=CLAY,lw=1.25,marker="o",ms=3.5,label="Closest sampled ray so far")
    ax.plot(entry,.375,"o",ms=5,mec=CLAY,mfc="white",mew=1.2)
    ax.annotate(f"First sphere entry  {entry:.4f}",(entry,.375),xytext=(.217,.35),
                arrowprops=dict(arrowstyle="-",color=CLAY,lw=.8),color=CLAY,fontsize=7.3)
    ax.legend(handles=[band,line],loc="lower center",bbox_to_anchor=(.5,1.02),ncol=2,frameon=False)
    fig.savefig(ROOT/"paper/adaptive.pdf",metadata={"CreationDate":None})
    svg = ROOT/"docs/adaptive.svg"
    fig.savefig(svg,metadata={"Date":None})
    svg.write_text("".join(line.rstrip()+"\n" for line in svg.read_text().splitlines()))
    plt.close(fig)


if __name__=="__main__":
    main()
