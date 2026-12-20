"""
Task 14B - Representative FEA of one clipped-delta fin (LC2b, Max-Q).
Pipeline: gmsh (geometry + 2nd-order tet mesh)  ->  CalculiX ccx (linear static)
          ->  Python post-processing (tables + 4 plots).
Units inside the solver: mm, N, MPa, tonne/mm^3.
"""
import sys, os, subprocess, json, math
import numpy as np
import gmsh

# ---------------- inputs (frozen from Task 14A / Task 13) ----------------
CR, CT, S = 300.0, 100.0, 150.0          # root chord, tip chord, semi-span (mm)
P_MPa = 466.6 / (0.5*(CR+CT)*S*1e-6) * 1e-6   # 466.6 N / 0.03 m^2 -> MPa
MATS = {
    "Al6061T6": dict(E=68900.0, nu=0.33, rho=2.7e-9, Sy=276.0, label="Al 6061-T6"),
    "G10":      dict(E=20000.0, nu=0.28, rho=1.85e-9, Sy=250.0, label="G10 (F_c)"),
}
LE_SWEEP_X = CR - CT   # tip LE offset: trailing edge straight (unswept), LE swept

def build_mesh(name, t, h_glob, h_root):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    occ = gmsh.model.occ
    pts = [occ.addPoint(0,0,0), occ.addPoint(CR,0,0),
           occ.addPoint(CR,S,0), occ.addPoint(LE_SWEEP_X,S,0)]
    lines = [occ.addLine(pts[i], pts[(i+1)%4]) for i in range(4)]
    surf = occ.addPlaneSurface([occ.addCurveLoop(lines)])
    occ.extrude([(2,surf)], 0, 0, t)
    occ.synchronize()
    # size field: fine near root (y=0), coarse elsewhere
    f = gmsh.model.mesh.field
    f.add("Box", 1)
    f.setNumber(1,"VIn",h_root); f.setNumber(1,"VOut",h_glob)
    f.setNumber(1,"XMin",-1); f.setNumber(1,"XMax",CR+1)
    f.setNumber(1,"YMin",-1); f.setNumber(1,"YMax",15.0)
    f.setNumber(1,"ZMin",-1); f.setNumber(1,"ZMax",t+1)
    f.setNumber(1,"Thickness",20.0)
    f.setAsBackgroundMesh(1)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary",0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints",0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature",0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", min(h_glob, t/2.1))  # >=3 elems through thickness
    gmsh.option.setNumber("Mesh.ElementOrder",2)
    gmsh.option.setNumber("Mesh.SecondOrderLinear",1)
    gmsh.option.setNumber("Mesh.Optimize",1)
    gmsh.model.mesh.generate(3)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    xyz = xyz.reshape(-1,3)
    et, etags, enodes = gmsh.model.mesh.getElements(3)
    i10 = list(et).index(11)          # 10-node tet
    tets = enodes[i10].reshape(-1,10)
    gmsh.write(name + ".msh")
    gmsh.finalize()
    return tags.astype(int), xyz, tets.astype(int)

def write_inp(path, tags, xyz, tets, mat, t):
    nid = {int(k):i for i,k in enumerate(tags)}
    X = xyz
    # gmsh tet10 order: 0-3 corners, 4:(0,1) 5:(1,2) 6:(2,0) 7:(3,0) 8:(3,2) 9:(3,1)
    # ccx C3D10 order:   0-3 corners, 4:(0,1) 5:(1,2) 6:(2,0) 7:(0,3) 8:(1,3) 9:(2,3)
    perm = [0,1,2,3,4,5,6,7,9,8]
    tets_c = tets[:, perm]
    root = [int(k) for k,p in zip(tags,X) if abs(p[1]) < 1e-6]
    # pressure on face z=0 (pushes +z). consistent nodal loads for tri6:
    # corners 0, mid-sides A/3 each. Find faces of tets lying on z=0.
    loads = {}
    face_def = [(0,1,2,4,5,6),(0,1,3,4,9,7),(1,2,3,5,8,9),(0,2,3,6,8,7)]  # ccx numbering
    zc = {int(k):p[2] for k,p in zip(tags,X)}
    area_tot = 0.0
    for el in tets_c:
        for fd in face_def:
            c = [int(el[i]) for i in fd[:3]]
            if all(abs(zc[n]) < 1e-9 for n in c):
                P = np.array([X[nid[n]] for n in c])
                A = 0.5*np.linalg.norm(np.cross(P[1]-P[0], P[2]-P[0]))
                area_tot += A
                for m in fd[3:]:
                    loads[int(el[m])] = loads.get(int(el[m]),0.0) + P_MPa*A/3.0
    with open(path,"w") as fo:
        fo.write("** Task 14B clipped-delta fin, units mm-N-MPa\n*NODE, NSET=NALL\n")
        for k,p in zip(tags,X): fo.write(f"{k}, {p[0]:.6f}, {p[1]:.6f}, {p[2]:.6f}\n")
        fo.write("*ELEMENT, TYPE=C3D10, ELSET=FIN\n")
        for i,el in enumerate(tets_c,1): fo.write(f"{i}, " + ", ".join(str(int(n)) for n in el) + "\n")
        fo.write("*NSET, NSET=ROOT\n")
        for i in range(0,len(root),10): fo.write(", ".join(map(str,root[i:i+10]))+"\n")
        fo.write(f"*MATERIAL, NAME=MAT\n*ELASTIC\n{mat['E']}, {mat['nu']}\n*DENSITY\n{mat['rho']}\n")
        fo.write("*SOLID SECTION, ELSET=FIN, MATERIAL=MAT\n")
        fo.write("*BOUNDARY\nROOT, 1, 3, 0.0\n")
        fo.write("*STEP\n*STATIC\n*CLOAD\n")
        for n,F in loads.items(): fo.write(f"{n}, 3, {F:.8e}\n")
        fo.write("*NODE FILE\nU, RF\n*EL FILE\nS\n*NODE PRINT, NSET=ROOT, TOTALS=ONLY\nRF\n*END STEP\n")
    return area_tot, sum(loads.values()), len(root)

def read_frd(path):
    blocks = {}; cur=None; data={}
    with open(path) as f:
        for line in f:
            if line.startswith("    1PSTEP") : continue
            if line.startswith(" -4"):
                cur = line.split()[1]; data={}
            elif line.startswith(" -1") and cur:
                n = int(line[3:13]); vals=[float(line[13+12*i:25+12*i]) for i in range((len(line.rstrip())-13)//12)]
                data[n]=vals
            elif line.startswith(" -3") and cur:
                blocks[cur]=data; cur=None
    return blocks

def run_case(name, matkey, t, h_glob, h_root, outdir):
    mat = MATS[matkey]
    os.makedirs(outdir, exist_ok=True)
    cwd = os.getcwd(); os.chdir(outdir)
    tags, xyz, tets = build_mesh(name, t, h_glob, h_root)
    A, Fsum, nroot = write_inp(name+".inp", tags, xyz, tets, mat, t)
    subprocess.run(["ccx","-i",name], check=True, stdout=open(name+".log","w"),
                   env=dict(os.environ, OMP_NUM_THREADS="4"))
    b = read_frd(name+".frd")
    os.chdir(cwd)
    U = np.array([b["DISP"][int(k)][:3] for k in tags])
    Sg = np.array([b["STRESS"][int(k)][:6] for k in tags])   # sxx syy szz sxy syz szx
    sx,sy,sz,txy,tyz,tzx = Sg.T
    vm = np.sqrt(0.5*((sx-sy)**2+(sy-sz)**2+(sz-sx)**2)+3*(txy**2+tyz**2+tzx**2))
    return dict(name=name, mat=mat, t=t, tags=tags, xyz=xyz, tets=tets, U=U, S=Sg, vm=vm,
                area=A, F=Fsum, nroot=nroot, nnodes=len(tags), nelem=len(tets))

if __name__ == "__main__":
    out = sys.argv[1]
    import pickle
    cases = [
      ("al63_coarse","Al6061T6",6.3,6.0,3.0),
      ("al63_medium","Al6061T6",6.3,4.0,1.5),
      ("al63_fine",  "Al6061T6",6.3,3.0,1.0),
      ("g10_60_medium","G10",6.0,4.0,1.5),
    ]
    res = {}
    for c in cases:
        r = run_case(*c, outdir=out); res[c[0]] = r
        print(c[0], r["nnodes"], r["nelem"], "F=%.1f N"%r["F"], "VMmax=%.2f"%r["vm"].max(),
              "Umax=%.3f"%np.linalg.norm(r["U"],axis=1).max())
    pickle.dump(res, open(os.path.join(out,"results.pkl"),"wb"))
