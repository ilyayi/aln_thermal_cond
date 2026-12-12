import json, numpy as np, cowos, study
out={}
for sc in ("h100","hbm4"):
    r,(m,Ts,meta)=cowos.run(study.SCEN[sc])
    T=Ts[0]; p=meta["p"]
    hx0,hx1=meta["hx"]; dm=(p["hbm_fp"]-p["hbm_die"])/2
    cols={"gpu_center":(0.1,0.1),"hbm_phy":(hx0+dm+p["phy_w"]/2,0.1),"hbm_mid":((hx0+hx1)/2,0.1)}
    res={}
    for name,(x,y) in cols.items():
        c=cowos.column(m,T,x,y)
        # drop per material group: T at bottom-most to top-most cell of each contiguous group
        groups=[]
        for z,t,mat in c:
            if groups and groups[-1][0]==mat: groups[-1][2]=t; groups[-1][4]=z
            else: groups.append([mat,t,t,z,z])
        res[name]=dict(col=[(round(z,1),round(t,2),mat) for z,t,mat in c],
                       groups=[(g[0],round(g[1],2),round(g[2],2)) for g in groups])
    out[sc]=dict(summary=r,cols=res, Ttop_plane=None)
    # lid-bottom temperature map along x at y=0.1 (shows GPU heat spreading over HBM)
    j=int(np.searchsorted(m.ye,0.1e-3)-1); kl=int(np.searchsorted(m.ze,meta["z"]["lid"][0]+1e-7)-1)
    out[sc]["lid_line"]=[(round(m.xc[i]*1e3,2),round(float(T[i,j,kl]),2),round(float(Ts[1][i,j,kl]),2)) for i in range(m.shape[0])]
    kd=int(np.searchsorted(m.ze,meta["zd0"]+30e-6)-1)
    out[sc]["die_line"]=[(round(m.xc[i]*1e3,2),round(float(T[i,j,kd]),2),round(float(Ts[1][i,j,kd]),2)) for i in range(m.shape[0])]
json.dump(out,open("results/profiles.json","w"))
for sc in out:
    print("==",sc)
    for name,v in out[sc]["cols"].items():
        print(" ",name)
        prev=None
        for g in v["groups"]:
            print(f"     {g[0]:12s} {g[1]:7.2f} -> {g[2]:7.2f}")
