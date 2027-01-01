"""Rebuild the switch diagram from the SDK and finite-pulse archive."""
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gravity_computer.parametric import THREE,propagate

INK="#193848"
TEAL="#00736e"
RUST="#ae4625"
GRAY="#627584"


def pulse_rows():
    rows=[{},{}]
    which=0
    for line in (ROOT/"results/pulses.txt").read_text().splitlines():
        if line.startswith("Three-stage switch"):
            which=1
        parts=line.split()
        if len(parts)>8 and parts[0] in ("gaussian","order64","gentle","combined","loss2"):
            rows[which][parts[0]]=100*float(parts[7])
    return rows


def draw():
    mpl.rcParams.update({"font.size":8,"text.color":INK,"axes.labelcolor":INK,
                    "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":INK,
                    "axes.spines.top":False,"axes.spines.right":False,
                    "axes.linewidth":.6,"svg.hashsalt":"parametric","pdf.fonttype":42,
                    "legend.frameon":False,"legend.fontsize":7.3})
    fig,(a,b)=plt.subplots(1,2,figsize=(6.5,2.71))
    fig.subplots_adjust(left=.097,right=.976,top=.71,bottom=.21,wspace=.67)
    for ax,title in zip((a,b),("A    Restoring a signed seed","B    Worst child error")):
        ax.text(.49,1.40,title,ha="center",weight="bold",size=9.2,transform=ax.transAxes)
        ax.set_axisbelow(True)
    s=np.linspace(0,3.5,751)
    x=s/np.sqrt(3)
    a.grid(axis="y",color="#d5dedf",lw=.5)
    for k,c,label,style in zip(THREE,(RUST,GRAY,TEAL),("First","Second","Child"),("-","--","-")):
        x=np.array([propagate(v,k.pump,k.length)[0] for v in x])
        if k==THREE[-1]:
            x/=np.sqrt(2)
        a.plot(s,x,lw=1.5,c=c,ls=style,label=label)
    for j in (1,3):
        a.plot([j,j],[0,1],":",color=INK,lw=.7)
        a.plot(j,1,"o",color=TEAL,ms=4)
        a.plot(j,np.sqrt(2)/3,"o",mfc="white",mec=RUST,ms=3.6)
    a.set(xlim=(0,3.5),ylim=(0,1.1),yticks=(0,.25,.5,.75,1),xticks=[0,1,2,3],
          xlabel="Unsigned drive   |x + y + R|",ylabel="Field magnitude")
    a.legend(ncol=3,loc="lower center",bbox_to_anchor=(.48,1.03),handlelength=1.2,handletextpad=.32,columnspacing=.7)
    rows=pulse_rows()
    keys=("gaussian","order64","gentle","combined","loss2")
    b.set_xscale("log")
    b.axvspan(1.35,6.4,color="#e2f3ef")
    b.axvline(6.4,c=INK,lw=.8,ls="--")
    for j,key in enumerate(keys):
        x,y=rows[0][key],rows[1][key]
        b.plot([x,y],[j,j],lw=1,c="#b6c1c6")
        b.plot(x,j,"s",ms=4.5,c=RUST,label="Two stages" if not j else None)
        b.plot(y,j,"o",ms=4.5,c=TEAL,label="Three stages" if not j else None)
    b.set(xlim=(1.35,44),ylim=(4.6,-.6),yticks=range(len(keys)),xlabel="Relative waveform error (%)")
    b.set_yticklabels(["Gaussian","Flat top","Mild","Combined","High loss"])
    b.set_xticks([2,4,6.4,10,20,40],["2","4","6.4","10","20","40"])
    b.minorticks_off()
    b.legend(ncol=2,loc="lower center",bbox_to_anchor=(.47,1.03),handlelength=1,handletextpad=.3,columnspacing=1)
    fig.savefig(ROOT/"paper/switch.pdf",metadata={"CreationDate":None})
    output=ROOT/"docs/switch.svg"
    fig.savefig(output,metadata={"Date":None})
    output.write_text("".join(line.rstrip()+"\n" for line in output.read_text().splitlines()))
    plt.close(fig)


if __name__=="__main__":
    draw()
