import sympy as sp

s = sp.symbols("s", complex=True)
R1, R2, R3, I, C1, C2 = sp.symbols(
    "R1, R2, R3, I, C1, C2", positive=True)
PR1, PR2, PR3, PI, PC1, PC2, \
QR1, QR2, QR3, QI, QC1, QC2 = sp.symbols(
    "PR1, PR2, PR3, PI, PC1, PC2," \
    "QR1, QR2, QR3, QI, QC1, QC2", complex=True)
PS, QS = sp.symbols("PS, QS", complex=True)
ZR1, ZR2, ZR3, ZI, ZC1, ZC2 = sp.symbols(
    "ZR1, ZR2, ZR3, ZI, ZC1, ZC2", complex=True)

vars_input = [PS, QS]
vars_unknown = [PR1, PR2, PR3, PI, PC1, PC2, 
                QR1, QR2, QR3, QI, QC1, QC2]
input_indices = [0, 1] # PS, QS
output_indices = [4,9] # PC1, QI

# Elem
eqs_ele = [
    PR1-QR1*ZR1,
    PR2-QR2*ZR2, 
    PR3-QR3*ZR3, 
    PI-QI*ZI,
    PC1-QC1*ZC1, 
    PC2-QC2*ZC2,
]

# Cont
eqs_con = [
    QC1+QI-QR1,
    QI-QR2,
    QC2+QR3-QS-QI,
]

# Compat
eqs_com = [
    PS-PR1-PC1,
    PC1-PR2-PI-PC2,
    PC2-PR3,
]

impedance_rules = {
   ZR1: R1,
   ZR2: R2,
   ZR3: R3,
   ZI: I*s,
   ZC1: 1/(C1*s),
   ZC2: 1/(C2*s),
}

eqs = eqs_ele + eqs_con + eqs_com
sol = sp.solve(eqs, vars_unknown, dict=True)

for outie in output_indices:
    print(sol[0][vars_unknown[outie]])

H = sp.zeros(len(vars_unknown), len(vars_input))
for i, un_ in enumerate(vars_unknown):
    for j, in_ in enumerate(vars_input):
        sub_dict = {an_in_: 0 for an_in_ in vars_input if an_in_ != in_}
        H[i, j] = sol[0][un_].subs(sub_dict).subs(impedance_rules)
        H[i, j] = H[i, j].subs(in_, 1).simplify()  # Input to 1
        H[i, j] = H[i, j].expand(numer=True).expand(denom=True)
        H[i, j] = sp.rcollect(H[i, j], s)  # Collect terms in s

for i, j in zip(output_indices, input_indices):
    print(f"H_{i}{j}(s) = Y_{i}(s) / U_{j}(s)")
    print(H[i, j])