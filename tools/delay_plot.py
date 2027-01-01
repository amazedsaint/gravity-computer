"""Render the timing and signed response measurements from the shipped tables."""
from pathlib import Path
import json
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from delay_audit import ROOT, score, prediction

INK,TEAL,RUST="#153845","#006c70","#ae4625"


def main():
    d=json.loads((ROOT/"results/delayed.json").read_text())
    spectra=json.loads((ROOT/"results/dispersion.json").read_text())
    mpl.rcParams.update({"font.size":7.5,"text.color":INK,"axes.labelcolor":INK,
                         "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":INK,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.55,
                         "ytick.major.size":0,"xtick.major.size":2,"legend.fontsize":7,
                         "legend.frameon":False,"svg.hashsalt":"delay","pdf.fonttype":42})
    fig,(a,b)=plt.subplots(1,2,figsize=(5.55,2.68))
    fig.subplots_adjust(left=.102,right=.98,bottom=.19,top=.73,wspace=.38)
    for ax,title in ((a,"A    Flat-wave calibration"),(b,"B    Mixed response at both ports")):
        ax.text(.5,1.38,title,ha="center",size=8.5,weight="bold",transform=ax.transAxes)
        ax.grid(axis="y",color="#d7e0e4",lw=.5)
        ax.set_axisbelow(True)
    t=np.arange(96,225)/128
    a.plot(t,[prediction(v,1.25) for v in t],lw=1.1,c=TEAL,label="Exact linear")
    ts=np.arange(6,15)/8
    a.plot(ts,spectra["16"][5:14],lw=1,c=RUST,ls="--",label="Stencil")
    a.plot(ts,d["weak16"]["xy"][5:14],"o",ms=3,mfc="white",mec=RUST,label="Weak")
    a.set(xticks=[.75,1,1.25,1.5,1.75],xlim=(.72,1.78),ylabel="Central Kxy / p",xlabel="Coordinate time",
          ylim=(-.045,.034))
    a.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1.01),
             handlelength=1.2,handletextpad=.25,columnspacing=.65)
    n=(8,12,16)
    off=[score(d[f"m0_{j}"])["off"][0][0]*1e8 for j in n]
    points=[np.array([s[0] for s in score(d[f"m3_{j}"]).values()])*1e8 for j in n]
    for k,(j,data) in enumerate(zip(n,points)):
        b.vlines(j+.19,data.min(),data.max(),color=RUST,lw=2.7,label="Pump phases" if not k else None)
        b.plot([j+.19]*2,[data.min(),data.max()],"_",color=RUST,ms=6)
    b.plot(np.array(n)-.19,off,"o",ms=4,c=TEAL,label="Off")
    b.set(xticks=n,xlim=(6,18),ylabel="Signed q  (×10⁻⁸)",xlabel="Cells per unit",ylim=(0,2.05))
    b.legend(ncol=2,loc="lower center",bbox_to_anchor=(.5,1.01),handletextpad=.25,columnspacing=.8)
    fig.savefig(ROOT/"paper/delay.pdf",metadata={"CreationDate":None})
    path=ROOT/"docs/delay.svg"
    fig.savefig(path,metadata={"Date":None})
    path.write_text("".join(line.rstrip()+"\n" for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__=="__main__":
    main()
