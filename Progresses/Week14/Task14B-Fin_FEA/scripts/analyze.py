import pickle, numpy as np, sys
res = pickle.load(open(sys.argv[1],"rb"))
for k,r in res.items():
    X=r["xyz"]; vm=r["vm"]; S=r["S"]; U=r["U"]; t=r["t"]
    i=np.argmax(vm); umag=np.linalg.norm(U,axis=1)
    surf=(np.abs(X[:,2])<1e-6)|(np.abs(X[:,2]-t)<1e-6)
    # root line surface nodes, chord 60..240 (away from corners)
    rl = surf&(np.abs(X[:,1])<1e-6)
    mid = rl&(X[:,0]>60)&(X[:,0]<240)
    # mean |syy| at y=10mm band
    band = surf&(np.abs(X[:,1]-10)<1.0)&(X[:,0]>60)&(X[:,0]<260)
    # root moment from fixed beam: M=sum F*y
    print(k, "nodes",r["nnodes"],"elem",r["nelem"],
      "VMmax %.2f at (%.1f,%.1f,%.2f)"%(vm[i],*X[i]),
      "Umax %.3f"%umag.max(),
      "root-line VM mid-chord mean %.2f max %.2f"%(vm[mid].mean(), vm[mid].max()),
      "|syy| root mid mean %.2f"%np.abs(S[mid,1]).mean(),
      "VM at y=10 %.2f"%vm[band].mean(), "FoS_min %.2f"%(r["mat"]["Sy"]/vm.max()))
