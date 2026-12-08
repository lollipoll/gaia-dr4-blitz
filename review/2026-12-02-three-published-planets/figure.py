"""Plot fixed-mass likelihood tests at the e <= 0.85 limit used in the release."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE=Path(__file__).resolve().parent
fig,axes=plt.subplots(1,3,figsize=(11,4.1),sharey=True)
for ax,hd,name in zip(axes,[45665,17591,189987],["Frosty Wilma","Queen Wilma","Wilma’s Shadow"]):
    st=json.loads((HERE/f"stress_{hd}.json").read_text())["release"]
    hi=json.loads((HERE/f"dace_check_{hd}.json").read_text())["fits"][1]
    sets=[([r for r in st["mass_tests"] if r["cap"]==.85],st["reference_by_cap"]["0.85"],"o","#31659b"),
          (hi["fixed"],hi["free"],"+","#a74025")]
    for rows,ref,marker,color in sets:
        ax.scatter([r["mass"] for r in rows],[r["chi2"]-ref["chi2"] for r in rows],s=54 if marker=="+" else 45,
                   marker=marker,color=color,facecolors="none" if marker=="o" else color,linewidths=1.6,zorder=3)
    ax.axhline(9,color="#aaa",ls=":",lw=1.2)
    ax.axvline(13,color="#aaa",ls="--",lw=1)
    ax.set(xlim=(0,22),ylim=(-.8,26),xticks=[0,5,10,13,20],xlabel="Companion mass (Jupiter masses)")
    ax.set_title(f"HD {hd}\n{name}",fontsize=12)
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",alpha=.15)
axes[0].set_ylabel("Increase in χ² from best fit")
handles=[Line2D([],[],color="#31659b",marker="o",mfc="none",ls="",label="Published data, transit-level fit"),
         Line2D([],[],color="#a74025",marker="+",ls="",label="With Hipparcos scans and updated velocities"),
         Line2D([],[],color="#aaa",ls=":",label="Release comparison threshold (Δχ² = 9)")]
fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.003),ncol=3,frameon=False,fontsize=9)
fig.suptitle("How well can a heavier companion reproduce each signal?",fontweight="bold",fontsize=15)
fig.subplots_adjust(left=.08,right=.98,top=.78,bottom=.23,wspace=.22)
fig.savefig(HERE/"mass-comparison.png",dpi=160)
