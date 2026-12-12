"""Prova de l'origen de l'error del balanç d'energia (verificació V3).
Executa:  python run_balanc.py     (cal numpy i scipy; casting_py.py a la mateixa carpeta)
"""
from casting_py import params, solver, post

print("1) Reproducció del cas de referència (valors MATLAB: 3,879 mm; 145,6 kW; z_S 1,58 m; -1,23 %)")
r = post(solver(params()))
print(f"   crosta {r['shell']:.3f} mm  Q_motlle {r['Qmot']:.1f} kW  z_S {r['zS']:.2f} m  "
      f"error {r['err']:+.2f} %  R_final {r['Rend']:.3f} mm")

print("\n2) Error del balanç segons el contrast de densitat i el model de contorn")
casos = [("Referència", {}),
         ("Densitat variable, sense air gap", dict(gap="contact")),
         ("rho_s = rho_l", dict(rs=8000.0)),
         ("rho_s = rho_l, h_c = 500 (crosta prima)", dict(rs=8000.0, hc=500.0)),
         ("rho_s = 8175 (contrast meitat)", dict(rs=8175.0)),
         ("rho_s = 8700 (contrast doble)", dict(rs=8700.0))]
for nom, kw in casos:
    P = params(**kw)
    r = post(solver(P))
    print(f"   {nom:42s} drho/rho = {1 - P['rl'] / P['rs']:.4f}   error = {r['err']:+.3f} %   "
          f"crosta = {r['shell']:.2f} mm")

print("\n3) Convergència amb Nz per a rho_s = rho_l")
for Nz in (600, 1200, 2400):
    r = post(solver(params(rs=8000.0, Nz=Nz)))
    print(f"   Nz = {Nz:4d}   error = {r['err']:+.3f} %")
