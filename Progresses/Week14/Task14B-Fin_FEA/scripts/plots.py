import pickle, numpy as np, sys, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
from matplotlib.patches import Polygon
res = pickle.load(open(sys.argv[1],"rb")); out=sys.argv[2]; os.makedirs(out,exist_ok=True)
r = res["al63_medium"]; X=r["xyz"]; t=r["t"]; tets=r["tets"]
idx = {int(k):i for i,k in enumerate(r["tags"])}
plt.rcParams.update({"font.size":11,"axes.titlesize":13,"savefig.dpi":300})
def face_tris(z):
    tris=set()
    for el in tets:
        c=[idx[int(n)] for n in el[:4]]
        on=[i for i in c if abs(X[i,2]-z)<1e-6]
        if len(on)==3: tris.add(tuple(sorted(on)))
    return np.array(list(tris))
Tb, Tt = face_tris(0.0), face_tris(t)
outline=np.array([[0,0],[300,0],[300,150],[200,150]])
def setup(ax,title):
    ax.add_patch(Polygon(outline,fill=False,lw=1.2,ec="#333"))
    ax.set_aspect("equal"); ax.set_xlim(-15,320); ax.set_ylim(-28,165)
    ax.set_xlabel("Chordwise x (mm)"); ax.set_ylabel("Spanwise y (mm)"); ax.set_title(title)
    ax.plot([0,300],[0,0],color="#555",lw=5,solid_capstyle="butt")
    ax.text(150,-20,"Fixed support: root face (300 mm)",ha="center",fontsize=9,color="#333")

# 1 Mesh & BC
fig,axs=plt.subplots(1,2,figsize=(13,5.6),gridspec_kw=dict(width_ratios=[2.2,1]))
ax=axs[0]
ax.triplot(mtri.Triangulation(X[:,0],X[:,1],Tb),lw=0.25,color="#2a5d9f")
setup(ax,"(1) Mesh & boundary conditions — bottom face")
for xx in np.linspace(40,280,7):
    for yy in [40,90]:
        if xx >= 200*yy/150+8:
            ax.plot(xx,yy,"o",ms=11,mfc="white",mec="#b2182b",mew=1.5); ax.plot(xx,yy,".",ms=5,color="#b2182b")
ax.text(230,70,"Uniform pressure p = 15.55 kPa\n(N_fin = 466.6 N, out of plane, ⊙ = +z)",
        ha="center",fontsize=9,bbox=dict(fc="white",ec="#999"))
ax2=axs[1]
# edge view at root region: nodes near x=150 slice
sel=np.abs(X[:,0]-150)<0.8
ax2.scatter(X[sel,1],X[sel,2],s=3,color="#2a5d9f")
ax2.set_xlim(-1,40); ax2.set_ylim(-1,7.5); ax2.set_aspect("equal")
ax2.set_xlabel("y (mm)"); ax2.set_ylabel("Thickness z (mm)")
ax2.set_title("Section x = 150 mm near root\n(nodes; 1.5 mm root refinement)",fontsize=11)
ax2.axvline(0,color="#555",lw=4)
fig.text(0.01,0.01,f"C3D10 (2nd-order tet) | nodes {r['nnodes']:,} | elements {r['nelem']:,} | global 4 mm, root 1.5 mm, ≥3 elements through 6.3 mm",fontsize=9)
plt.tight_layout(rect=(0,0.03,1,1)); fig.savefig(f"{out}/fig1_mesh_bc.png"); plt.close()

def contour(field,title,label,fname,cmap,vmin=None,vmax=None,mark="max",fmt="%.2f"):
    fig,axs=plt.subplots(1,2,figsize=(14,5.4))
    for ax,T,nm in [(axs[0],Tb,"Bottom face z = 0 (loaded, tension at root)"),(axs[1],Tt,f"Top face z = {t} mm (compression at root)")]:
        tri=mtri.Triangulation(X[:,0],X[:,1],T)
        cs=ax.tripcolor(tri,field,shading="gouraud",cmap=cmap,vmin=vmin,vmax=vmax)
        setup(ax,nm)
        nodes=np.unique(T); i=nodes[np.argmax(field[nodes])] if mark=="max" else nodes[np.argmin(field[nodes])]
        ax.plot(X[i,0],X[i,1],"o",ms=8,mfc="none",mec="k",mew=1.5)
        ax.annotate(("Max " if mark=="max" else "Min ")+fmt%field[i]+(" "+label.split("(")[-1].rstrip(")") if "(" in label else ""),
            xy=(X[i,0],X[i,1]),xytext=(X[i,0]-110,X[i,1]+60),fontsize=10,
            arrowprops=dict(arrowstyle="->"),bbox=dict(fc="white",ec="#999"))
    cb=fig.colorbar(cs,ax=axs,shrink=0.85,pad=0.02); cb.set_label(label)
    fig.suptitle(title,fontsize=14,y=0.9); fig.savefig(f"{out}/{fname}",bbox_inches="tight"); plt.close()

vm=r["vm"]; um=np.linalg.norm(r["U"],axis=1); fos=r["mat"]["Sy"]/np.maximum(vm,1e-6)
contour(vm,"(2) Von Mises stress — Al 6061-T6, t = 6.3 mm, LC2b","Von Mises stress (MPa)","fig2_von_mises.png","YlOrRd",0,vm.max())
contour(um,"(3) Total displacement — Al 6061-T6, t = 6.3 mm, LC2b","Total displacement (mm)","fig3_displacement.png","Blues",0,um.max(),fmt="%.3f")
contour(np.minimum(fos,50),"(4) Factor of safety vs yield (σy = 276 MPa / σVM), display capped at 50","Factor of safety [-]","fig4_factor_of_safety.png","Greens_r",0,50,mark="min")

# convergence figure
names=["al63_coarse","al63_medium","al63_fine"]
n=[res[k]["nnodes"] for k in names]; pk=[res[k]["vm"].max() for k in names]
fig,ax=plt.subplots(figsize=(7,4.2))
ax.plot(n,pk,"o-",color="#2a5d9f",lw=2,ms=8,label="FEA peak Von Mises (root corner)")
ax.axhline(14.70,color="#555",ls="--",lw=1.5); ax.text(n[0],15.2,"Hand calc σb = 14.70 MPa",fontsize=9)
ax.axhspan(15,25,color="#999",alpha=0.15); ax.text(n[-1],15.6,"Expected 15–25 MPa",ha="right",fontsize=9)
for a,b,l in zip(n,pk,["coarse 6/3 mm","medium 4/1.5 mm","fine 3/1 mm"]): ax.annotate(f"{b:.1f} ({l})",(a,b),xytext=(0,8),textcoords="offset points",ha="center",fontsize=9)
ax.set_xlim(40000,320000); ax.set_xlabel("Number of nodes"); ax.set_ylabel("Peak Von Mises (MPa)"); ax.set_ylim(10,30); ax.grid(alpha=.3)
ax.set_title("Mesh convergence check (Al 6061-T6, 6.3 mm)")
fig.tight_layout(); fig.savefig(f"{out}/fig5_mesh_convergence.png"); plt.close()
