import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import json
from pathlib import Path
import numpy as np
from reverse import reverse
ink,green,orange="#16304A","#00685E","#AD551A"
fig=plt.figure(figsize=(9.4,3.35),facecolor="#F2F7F8")
fig.text(.043,.887,"Four forced sign changes at Q = 1.01",size=15,color=ink,weight="bold")
fig.text(.043,.805,"The curve follows a backward forced integration. Vertical bars enclose the five certified values.",size=10,color=ink)
ax=fig.add_axes([.091,.194,.85,.535],facecolor="none")
h=np.linspace(.039,.124,341)
y=reverse(h,6,3.e-10)
ax.plot(1000*h,y,color=green,lw=1.9)
ax.axhline(0,lw=1.2,color=ink)
for m,lo,hi in json.loads(Path("certificate.json").read_text()):
    ax.errorbar(m,(lo+hi)/2,yerr=(hi-lo)/2,ecolor=orange,capsize=5,elinewidth=2.2,capthick=1.7,fmt='none',zorder=3)
ax.set_xlim(38,123);ax.set_ylim(-43,54)
ax.spines[:].set_visible(False);ax.tick_params(colors=ink,length=0,labelsize=9)
ax.grid(axis="y",color="#CDD7DF",linewidth=.65);ax.set_axisbelow(True)
ax.set_xlabel("Sweep rate  1000 h",size=10,color=ink)
ax.set_ylabel("Projection",size=10,color=ink)
fig.savefig("cavities.png",dpi=205)
