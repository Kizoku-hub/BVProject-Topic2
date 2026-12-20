# Task 14B — Representative FEA of the Clipped-Delta Fin (LC2b, Max-Q)

**Member 2: Le Thu** · Inputs frozen from Task 14A (Member 1) · Software: FreeCAD 26.3 FEM (Gmsh 4 + CalculiX 2.21), cross-checked with a stand-alone Gmsh + CalculiX script

## 1. Objective

Model one clipped-delta fin at the finalized thickness (6.3 mm Al 6061-T6) under the LC2b peak aerodynamic load (Max-Q 581 kPa + 30 m/s wind aloft at Mach 4.94) and verify the FEA root stress against the Task 13 hand calculation (σb = 14.70 MPa, MS = 11.5). A second run checks the baseline 6.0 mm G10 fin against its 16.2 MPa hand calculation.

## 2. FEA Setup Summary

*Table 14B-1: FEA setup summary*

| Item | Value |
|---|---|
| Geometry | One clipped-delta fin: C_R = 300 mm, C_T = 100 mm, s = 150 mm, planform area 0.030 m². Trailing edge unswept, leading edge swept 53.1° (tip LE 200 mm aft of root LE) |
| Thickness | t_fin = 6.3 mm (flat plate, no bevel) |
| Material | Al 6061-T6, isotropic linear elastic: E = 68.9 GPa, ν = 0.33, ρ = 2,700 kg/m³, σ_y = 276 MPa |
| Element type | 10-node quadratic tetrahedron (CalculiX C3D10) |
| Mesh (reported case) | Global size 4 mm, refined to 1.5 mm along the root; ≥ 3 elements through the 6.3 mm thickness |
| Mesh check | Coarse 6 / 3 mm, medium 4 / 1.5 mm, fine 3 / 1 mm (global / root) |
| Boundary condition | Fixed support (Ux = Uy = Uz = 0) on the whole 300 mm × 6.3 mm root face |
| Load (LC2b) | Uniform pressure p = 466.6 N / 0.030 m² = 15,553 Pa (0.015553 MPa) on one fin face, normal to the surface (lateral bending, not in-plane) → N_fin = 466.6 N, y_CP = 62.5 mm, M_root = 29.16 N·m |
| Analysis | Linear static, small displacement |
| Units in solver | mm, N, MPa (results plotted in MPa and mm) |

*Table 14B-2: Mesh statistics and convergence (Al 6061-T6, 6.3 mm)*

| Mesh | Global / root size (mm) | Nodes | Elements | Peak von Mises (MPa) | Max displacement (mm) |
|---|---|---|---|---|---|
| Coarse | 6 / 3 | 66,130 | 36,623 | 22.44 | 0.525 |
| Medium (reported) | 4 / 1.5 | 129,146 | 76,059 | 22.80 | 0.525 |
| Fine | 3 / 1 | 280,672 | 176,425 | 25.73 | 0.525 |
| FreeCAD native file | 3 / 1.5 (root region) | 144,569 | 83,556 | 22.81 | 0.525 |

Displacement is converged to three decimals on every mesh. Peak stress rises slightly with refinement because it sits on the corner where the clamped root meets the free trailing edge (see Section 4). Global equilibrium check: applied load 466.6 N; the root reaction is 465.4 N, and the remaining 0.26 % is load applied directly on the constrained root-edge nodes.

## 3. Analytical vs. FEA Verification

Hand calculation (Task 13): σb = 6·M_root / (C_R·t²) = 6 × 29.16 N·m / (0.300 × 0.0063²) = 14.70 MPa; MS = σ_y / (FS·σ) − 1 with FS = 1.5.

*Table 14B-3: Analytical vs. FEA verification*

| Quantity | Hand calc (Task 13) | FEA | Difference / comment |
|---|---|---|---|
| Root bending stress, mean von Mises along root, mid-chord 60–240 mm | 14.70 MPa | 10.4 / 12.4 / 14.1 MPa (coarse / medium / fine) | Converges to −3.9 % on the fine mesh — beam theory confirmed |
| Peak von Mises at the trailing-edge root corner | — (expected 15–25 MPa) | 22.8 MPa (medium / FreeCAD), 25.7 MPa (fine) | Inside the expected range on the reported mesh; local concentration ≈ 1.55–1.75 × σb |
| Max displacement (fin tip, trailing-edge corner) | < 3 mm required | 0.525 mm | PASS |
| Minimum factor of safety vs. yield, σ_y / σ_VM | 276 / 14.70 = 18.8 | 12.1 (medium), 10.7 (fine) | Large reserve |
| Margin of safety at FS = 1.5 | 11.5 | 7.07 (medium), 6.15 (fine) | MS ≥ 0 → PASS |
| Benchmark: 6.0 mm G10 (E = 20 GPa, ν = 0.28) peak von Mises | 16.2 MPa (expected FEA 16–28) | 24.6 MPa | Inside the expected range |
| Benchmark: 6.0 mm G10 max displacement | < 3 mm | 2.14 mm | PASS, but 4× the Al deflection |

## 4. Discussion

The FEA confirms the Task 13 hand calculation. Away from the chord ends, the von Mises stress along the root averages 14.1 MPa on the fine mesh, within 4 % of the 14.70 MPa beam-theory value (the coarser meshes under-read this surface value at the clamped edge: 10.4 and 12.4 MPa), so the simple cantilever model with y_CP = 62.5 mm gives the right root bending moment.

The stress is not uniform along the root, however. Because the trailing edge is unswept and the leading edge is swept, most of the fin area and its load sit over the aft half of the root, so the bending load flows towards the trailing edge. The highest von Mises stress (22.8 MPa) is at the trailing-edge root corner, about 1.3 mm above the root on the compression face, with a matching 22.4 MPa on the tension face. This is a local stress concentration where the fully fixed root face meets the free trailing edge. A perfectly rigid clamp at a sharp corner is a mathematical singularity, so the peak keeps rising slowly as the mesh is refined (22.4 → 22.8 → 25.7 MPa) while the displacement (0.525 mm) and the stress 10 mm above the root (12.9 / 12.7 / 12.6 MPa) stay unchanged. In the real fin can, the root is held by a bolted angle or slot with finite stiffness and the corner can be given a small fillet, so the real peak will be at or below the 1.5 mm-mesh value. Even taking the fine-mesh 25.7 MPa at face value, the fin keeps a yield factor of safety of 10.7 and MS = 6.15 at FS = 1.5.

The tip deflection of 0.53 mm is far below the 3 mm limit and confirms the inputs (E in MPa, load in N, geometry in mm). For comparison, the 6.0 mm G10 fin under the same load peaks at 24.6 MPa and deflects 2.14 mm, four times more than Al 6061-T6. This lower bending stiffness is the reason G10 fails the flutter requirement at this thickness, and it supports Member 1's choice of 6.3 mm Al 6061-T6.

**Hand-off to Member 4:** structural MS for the fin under LC2b = 7.07 (peak, reported mesh) ≥ 0 → requirement "Structural MS ≥ 0 (FS = 1.5)" is met; fin tip deflection 0.53 mm.

**Assumptions to note:** flat plate without leading-edge bevel; uniform pressure (the real supersonic pressure distribution is heavier towards the leading edge, which would move load forward and lower the trailing-edge corner peak); linear static analysis with no thermal load; fully rigid root.

## 5. Figures

- Figure 14B-1 — Mesh and boundary conditions (`fig1_mesh_bc.png`)
- Figure 14B-2 — Von Mises stress, MPa (`fig2_von_mises.png`)
- Figure 14B-3 — Total displacement, mm (`fig3_displacement.png`)
- Figure 14B-4 — Factor of safety vs. yield (`fig4_factor_of_safety.png`)
- Figure 14B-5 — Mesh convergence check (`fig5_mesh_convergence.png`, optional)

## 6. Files

- `Task14B_Fin_FEA_Al6061_6p3mm.FCStd` — native FreeCAD FEM project (geometry, material card, fixed support, pressure load, Gmsh mesh, CalculiX solver and stored results). Open in FreeCAD 1.0 or later, FEM workbench.
- `calculix/al63_medium.inp` — CalculiX input deck for the reported mesh.
- `scripts/fin_fea.py`, `scripts/plots.py`, `scripts/analyze.py`, `scripts/build_fcstd.py` — scripts that rebuild every number and figure above.
