import sys, os, traceback
import FreeCAD as App
import Part, ObjectsFem
from femtools import ccxtools
from femmesh.gmshtools import GmshTools

OUT = os.environ["FIN_OUT"]
try:
    CR, CT, S, T = 300.0, 100.0, 150.0, 6.3
    doc = App.newDocument("Task14B_Fin_FEA")
    pts = [App.Vector(0,0,0), App.Vector(CR,0,0), App.Vector(CR,S,0), App.Vector(CR-CT,S,0), App.Vector(0,0,0)]
    face = Part.Face(Part.makePolygon(pts))
    solid = face.extrude(App.Vector(0,0,T))
    fin = doc.addObject("Part::Feature","Fin_ClippedDelta"); fin.Shape = solid
    doc.recompute()
    # identify faces
    root_face = bottom_face = None
    for i,f in enumerate(fin.Shape.Faces,1):
        c = f.CenterOfMass
        if abs(c.y) < 1e-6 and abs(f.normalAt(0,0).y) > 0.99: root_face = "Face%d"%i
        if abs(c.z) < 1e-6: bottom_face = "Face%d"%i
    print("root", root_face, "pressure", bottom_face)
    
    an = ObjectsFem.makeAnalysis(doc, "Analysis_LC2b")
    sol = ObjectsFem.makeSolverCalculiXCcxTools(doc, "CalculiX")
    sol.AnalysisType = "static"; sol.GeometricalNonlinearity = False
    an.addObject(sol)
    mat = ObjectsFem.makeMaterialSolid(doc, "Al6061_T6")
    m = mat.Material
    m.update({"Name":"Aluminium 6061-T6","YoungsModulus":"68900 MPa","PoissonRatio":"0.33",
              "Density":"2700 kg/m^3","YieldStrength":"276 MPa"})
    mat.Material = m
    an.addObject(mat)
    fix = ObjectsFem.makeConstraintFixed(doc, "Fixed_Root"); fix.References = [(fin, root_face)]; an.addObject(fix)
    pr = ObjectsFem.makeConstraintPressure(doc, "Pressure_LC2b_15553Pa")
    pr.References = [(fin, bottom_face)]
    pr.Pressure = "0.015553 MPa"
    pr.Reversed = False
    an.addObject(pr)
    mesh = ObjectsFem.makeMeshGmsh(doc, "FinMesh_tet10")
    mesh.Shape = fin; mesh.ElementOrder = "2nd"
    mesh.CharacteristicLengthMax = "3.0 mm"; mesh.CharacteristicLengthMin = "1.0 mm"
    an.addObject(mesh)
    reg = ObjectsFem.makeMeshRegion(doc, mesh, 1.5, "RootRefinement_1p5mm")
    reg.References = [(fin, root_face)]
    doc.recompute()
    gm = GmshTools(mesh); err = gm.create_mesh(); print("gmsh:", err)
    doc.recompute()
    print("nodes", mesh.FemMesh.NodeCount, "volumes", mesh.FemMesh.VolumeCount)
    fea = ccxtools.FemToolsCcx(an, sol)
    fea.purge_results(); fea.update_objects(); fea.setup_working_dir(os.path.join(OUT,"ccx_work"))
    msg = fea.check_prerequisites(); print("prereq:", msg)
    fea.write_inp_file(); fea.ccx_run(); fea.load_results()
    res = [o for o in doc.Objects if o.isDerivedFrom("Fem::FemResultObject")][0]
    import numpy as np
    vm = np.array(res.vonMises); disp = np.array(res.DisplacementLengths)
    print("FreeCAD VMmax %.2f MPa  Umax %.3f mm" % (vm.max(), disp.max()))
    doc.saveAs(os.path.join(OUT, "Task14B_Fin_FEA_Al6061_6p3mm.FCStd"))
    open(os.path.join(OUT,"freecad_summary.txt"),"w").write(
     "nodes %d\nelements %d\nVMmax_MPa %.3f\nUmax_mm %.4f\n" % (mesh.FemMesh.NodeCount, mesh.FemMesh.VolumeCount, vm.max(), disp.max()))
except Exception:
    traceback.print_exc()
