import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import cowos, study

# ---------- Fig 1: model (top view + side cut with temperature) ----------
r,(m,Ts,meta)=cowos.run(study.SCEN["hbm4"], extra_q=False)
T=Ts[0]; p=meta["p"]
fig,ax=plt.subplots(1,2,figsize=(15,5.6),gridspec_kw=dict(width_ratios=[1,1.6]))
a=ax[0]
H=p["pkg_half"]; gx,gy=meta["gx"],meta["gy"]; hx0,hx1=meta["hx"]
a.add_patch(Rectangle((-H,-H),2*H,2*H,fc="#eee",ec="k",label="substrate / lid 55 mm"))
ix=hx1+p["int_margin"]; iy=gy+p["int_margin"]
a.add_patch(Rectangle((-ix,-iy),2*ix,2*iy,fc="#cfe0f5",ec="#36c",label="Si interposer"))
a.add_patch(Rectangle((-gx,-gy),2*gx,2*gy,fc="#f4a",ec="k",label=f"GPU {p['gpu_w']:.0f}x{p['gpu_l']:.0f} mm"))
ny=p["n_hbm_side"]
for i in range(ny):
    yc=(i-(ny-1)/2)*p["hbm_pitch"]
    for s in (1,-1):
        x0=hx0 if s>0 else -hx1
        a.add_patch(Rectangle((x0,yc-p["hbm_fp"]/2),p["hbm_fp"],p["hbm_fp"],fc="#7c7",ec="k"))
        px=hx0 if s>0 else -hx0-p["phy_w"]
        a.add_patch(Rectangle((px+(0.25 if s>0 else -0.25),yc-p["hbm_fp"]/2),p["phy_w"],p["hbm_fp"],fc="#e33",ec="none"))
a.add_patch(Rectangle((0,0),H,H,fc="none",ec="b",lw=2.5,ls="--"))
a.text(H*0.5,H*0.72,"modelled quarter\n(symmetry)",color="b",ha="center",fontsize=9)
a.text(hx0+5.5,0,"HBM",ha="center",va="center",fontsize=9); a.text(0,0,"GPU",ha="center",fontsize=11)
a.text(-H+1,H-4,"red = HBM PHY strip (hot edge facing GPU)",color="#c00",fontsize=8)
a.set_xlim(-H-1,H+1); a.set_ylim(-H-1,H+1); a.set_aspect("equal"); a.set_title("Top view: GPU + 6 HBM on interposer (CoWoS-type)")
a.set_xlabel("mm"); a.legend(loc="lower left",fontsize=7)
# side cut at y≈2 mm, z by cell index so thin layers are visible
b=ax[1]
j=int(np.searchsorted(m.ye,2e-3)-1)
k0=int(np.searchsorted(m.ze, meta["z"]["c4"][0])-1)
im=b.pcolormesh(m.xe*1e3, np.arange(k0,m.shape[2]+1), T[:,j,k0:].T, cmap="inferno", shading="flat")
plt.colorbar(im,ax=b,label="°C")
lab={}
for k in range(k0,m.shape[2]):
    for i in (2, int(np.searchsorted(m.xe,(hx0+3)*1e-3))):
        n=m.mat_names[m.mat[i,j,k]]; lab.setdefault(n,k)
yt=[];yl=[]
for n,k in sorted(lab.items(), key=lambda t:t[1]):
    if n in("hbm_bond","hbm_cbeol"): continue
    yt.append(k+0.5); yl.append({"hbm_core":"DRAM dies + 16 bonds","gpu_si":"GPU Si (775 µm)","hbm_base":"HBM base die"}.get(n,n))
b.set_yticks(yt); b.set_yticklabels(yl,fontsize=7)
b.set_xlim(0,30); b.set_xlabel("x (mm) from package centre")
b.set_title(f"Side cut, HBM4 case (layers not to scale): GPU {r['T_gpu']:.0f} °C, DRAM {r['T_dram_max']:.0f} °C")
b.axvline(gx,color="w",lw=.6,ls=":"); b.axvline(hx0,color="w",lw=.6,ls=":"); b.axvline(hx1,color="w",lw=.6,ls=":")
b.text(gx/2,k0+3,"GPU",color="k",ha="center"); b.text((hx0+hx1)/2,k0+3,"HBM stack",color="w",ha="center")
plt.tight_layout(); plt.savefig("figs/1_model.png",dpi=110)

# ---------- Fig 2: results dashboard ----------
L=lambda f:{json.loads(l)["label"]:json.loads(l) for l in open(f)}
tor=L("results/tornado.jsonl"); aln=L("results/88/aln25d.jsonl"); mcm=L("results/88/mcm.jsonl"); sw=L("results/sweeps.jsonl")
fig,ax=plt.subplots(2,2,figsize=(15,10))
# (a) where DRAM heat comes from
a=ax[0,0]
rows=[("H100-class\n8-Hi, 12 W",tor["h100|base"]),("HBM4-class\n16-Hi, 30 W",tor["hbm4|base"])]
names=[n for n,_ in rows]; base=[r["hbm_split"]["base"]-35 for _,r in rows]
g=[r["hbm_split"]["from_gpu"] for _,r in rows]; o=[r["hbm_split"]["from_hbm"] for _,r in rows]
mm=mcm["mcm|soc_p|60"]["mem_split"]
names.append("Laptop SoC 60 W\n+ LPDDR"); base.append(mm["base"]-35); g.append(mm["from_soc"]); o.append(mm["from_mem"])
a.barh(names,base,color="#bbb",label="board/coolant offset")
a.barh(names,g,left=base,color="#f4a",label="from the GPU/SoC (via lid / spreader)")
a.barh(names,o,left=np.add(base,g),color="#7c7",label="memory's own heat (through its stack)")
a.set_xlabel("memory temperature rise above 35 °C coolant (K)"); a.legend(fontsize=8); a.set_title("A. Where the memory's heat comes from")
# (b) tornado HBM4 DRAM
a=ax[0,1]
b0=tor["hbm4|base"]["T_dram_max"]; items=[]
for nm,_ in study.TORNADO:
    lo=tor[f"hbm4|{nm}|x0.5"]["T_dram_max"]-b0; hi=tor[f"hbm4|{nm}|x2.0"]["T_dram_max"]-b0
    items.append((nm,lo,hi))
items.append(("gap 0.6→2.5 / 0.3 mm",tor["hbm4|gap|0.3"]["T_dram_max"]-b0,tor["hbm4|gap|2.5"]["T_dram_max"]-b0))
items.sort(key=lambda t:max(abs(t[1]),abs(t[2])))
y=np.arange(len(items))
a.barh(y,[t[1] for t in items],color="#e66",label="property ×0.5")
a.barh(y,[t[2] for t in items],color="#36c",label="property ×2")
a.set_yticks(y); a.set_yticklabels([t[0] for t in items],fontsize=8); a.axvline(0,color="k",lw=.7)
a.set_xlabel(f"change in DRAM peak (K), base {b0:.1f} °C"); a.legend(fontsize=8); a.set_title("B. What moves the HBM4 DRAM temperature (each layer ×½ / ×2)")
# (c) sweeps
a=ax[1,0]
def ser(sc,par):
    pts=sorted([(float(l.split("|")[2]),r["T_dram_max"]) for l,r in sw.items() if l.startswith(f"{sc}|{par}|")]); return zip(*pts)
for par,c,lbl in (("bond_kz","#7c7","HBM bond-layer k (W/m·K)"),("mold_k","#f90","mold k (W/m·K)"),("ub_kz","#888","µbump layer k (W/m·K)"),("gap","#36c","GPU–HBM gap (mm)")):
    x,yv=ser("hbm4",par); a.plot(x,yv,"o-",color=c,label=lbl)
a.set_xscale("log"); a.axhline(85,color="r",ls="--"); a.text(0.16,85.6,"85 °C refresh limit",color="r",fontsize=8)
gl=sw["hbm4|interposer|glass"]["T_dram_max"]; a.axhline(gl,color="k",ls=":",lw=.8); a.text(0.16,gl+0.5,f"glass/organic interposer ({gl:.0f} °C)",fontsize=8)
a.set_xlabel("parameter value (log)"); a.set_ylabel("DRAM peak °C (HBM4 case)"); a.legend(fontsize=8); a.set_title("C. One-at-a-time sweeps, HBM4 case")
# (d) AlN options
a=ax[1,1]
opts=["NCF","MUF","MUF+AlN filler","MUF+AlN+PHY bumps","HB SiCN","HB AlN","HB AlN + AlN BEOL","ideal bonds"]
nice=["NCF glue","MUF glue (today)","MUF + AlN filler","MUF + AlN + dummy bumps","hybrid bond (SiCN)","hybrid bond, AlN layer","hybrid + AlN in die BEOL","perfect bonds (limit)"]
w=0.27
for si,(sc,c) in enumerate((("h100","#bbb"),("b200die","#9bd"),("hbm4","#f4a"))):
    a.bar(np.arange(len(opts))+(si-1)*w,[aln[f"{sc}|{o}"]["T_dram_max"] for o in opts],w,color=c,label={"h100":"H100-class","b200die":"B200-class die","hbm4":"HBM4-class"}[sc])
a.axhline(85,color="r",ls="--"); a.set_ylim(50,102)
a.set_xticks(range(len(opts))); a.set_xticklabels(nice,rotation=30,ha="right",fontsize=8)
a.set_ylabel("DRAM peak °C"); a.legend(fontsize=8); a.set_title("D. AlN options inside the HBM stack")
plt.tight_layout(); plt.savefig("figs/2_results.png",dpi=110)
print("ok")
