"""Numbers for the 'physics behind the design' section of the AlN film page.
Each block names the course the principle comes from. Run: python3 principles.py"""
import numpy as np
from scipy.integrate import quad
sig=5.670e-8; T=300.0; kB=1.380649e-23; R=8.314
# ---- materials (literature / datasheet values; 'about') ----
kK,rhoK,cK,tK = 0.12,1420.,1090.,7.5e-6          # Kapton HN datasheet
rhoA,cA = 3260.,740.                              # AlN (bulk density, measured c_p at 300 K)
CK = rhoK*cK*tK                                    # J/m2K heat capacity per area of Kapton
print("== 1. Radiation loss (NANO 117: Stefan-Boltzmann)")
eps=0.95; h=4*eps*sig*T**3; print(f"h_rad = {h:.2f} W/m2K")
print("== 2. Fin decay length (NANO 117: Fourier + energy balance)")
cases={"bare Kapton":(0,3),"0.25 um/side k=3":(0.25e-6,3),"1 um/side k=3":(1e-6,3),"1 um/side k=10":(1e-6,10),"2 um/side k=10":(2e-6,10)}
for n,(t,k) in cases.items():
    G=kK*tK+k*2*t; L=np.sqrt(G/(2*h)); share=k*2*t/G
    print(f"{n:18s} G={G:.2e} W/K  L_d={L*1e3:.2f} mm  AlN share={share*100:.0f}%  pixel(15/L)={L/15*1e6:.0f} um  far clamp e^-10mm/L={np.exp(-0.01/L):.1e}")
hair=h+8; print(f"in air (h~{hair:.0f}): bare L_d={np.sqrt(kK*tK/(2*hair))*1e3:.2f} mm")
print("== 3. Through-thickness equilibration (NANO 158: diffusion time tau=L^2/4D; NANO 117: alpha=k/rho c)")
aK=kK/(rhoK*cK); d=tK+2*1e-6; tau=d**2/(4*aK); print(f"alpha_Kapton={aK:.2e} m2/s, tau={tau*1e3:.2f} ms vs heater period 2-10 s")
q=h*5; dT=q*tK/kK; print(f"top-bottom dT for 5 K rise: {dT*1e3:.1f} mK")
print("== 4. Periodic (Angstrom) thermal wave: m^2=(2h+i w C)/G")
for n,(t,k) in [("bare Kapton",(0,3)),("1 um/side k=3",(1e-6,3)),("2 um/side k=10",(2e-6,10))]:
    G=kK*tK+k*2*t; C=CK+rhoA*cA*2*t
    for f in [0.05,0.1,0.2,0.5]:
        w=2*np.pi*f; m=np.sqrt((2*h+1j*w*C)/G)
        print(f"  {n:16s} f={f:4.2f} Hz: amp decay length={1/m.real*1e3:.2f} mm, phase={np.degrees(m.imag)/1e3:.1f} deg/mm, loss rate 2h/C={2*h/C:.2f} 1/s, w={w:.2f}")
print("== 5. Heat capacity (NANO 148: Dulong-Petit vs Debye)")
M=40.99e-3; DP=6*R/M
def debye(th):
    x=th/T; I=quad(lambda u:u**4*np.exp(u)/(np.exp(u)-1)**2,0,x)[0]; return 6*R/M*3*(1/x)**3*I
for th in [950,1150]: print(f"theta_D={th} K: Debye c_v={debye(th):.0f} J/kgK")
print(f"Dulong-Petit 3R/atom: {DP:.0f} J/kgK; measured c_p ~{cA} J/kgK; DP/meas={DP/cA:.2f}")
for t in [0.25e-6,1e-6,2e-6]:
    CA=rhoA*cA*2*t; print(f"  AlN share of strip heat capacity at {t*1e6} um/side: {CA/(CA+CK)*100:.0f}%; k error if DP used: {((CK+rhoA*DP*2*t)/(CK+CA)-1)*100:.0f}%")
print("== 6. Thermal mismatch stress & curl (NANO 108: thermal strain, Hooke's law)")
Ef,nuf,af=200e9,0.24,4.5e-6; Es,nus,as_=2.5e9,0.34,20e-6; Tdep=300+273
de=(as_-af)*(Tdep-T); sig_f=Ef/(1-nuf)*de; print(f"mismatch strain={de:.2e}, film stress (fully constrained)={sig_f/1e9:.2f} GPa compressive")
# Timoshenko bilayer curvature
def kappa(tf,ts):
    m=tf/ts; n=(Ef/(1-nuf))/(Es/(1-nus)); hh=tf+ts
    return 6*de*(1+m)**2/(hh*(3*(1+m)**2+(1+m*n)*(m**2+1/(m*n))))
for tf in [0.25e-6,1e-6,2e-6]:
    for ts in [7.5e-6,12.5e-6]:
        kp=kappa(tf,ts); print(f"  AlN {tf*1e6} um on Kapton {ts*1e6} um one side: R={1/kp*1e3:.2f} mm")
print("  both sides equal: bending moments cancel -> R = infinite (flat)")
print("== 7. Heater (NANO 107: P=V^2/R, MOSFET) + lumped capacitance (NANO 117)")
V,Rh=12.,47.; P=V**2/Rh; Rds=0.05; I=V/Rh
print(f"P={P:.2f} W, I={I:.2f} A, MOSFET loss I^2 Rds={I**2*Rds*1e3:.1f} mW")
P1=2*P/np.pi; Pm=P/2
Cclamp=8960*385*(2*5e-3*10e-3*1.5e-3)+2e-3*900  # two Cu plates + ~2 g of resistor (Al-tab TO-220 like)
print(f"clamp+resistor C={Cclamp:.2f} J/K, square-wave fundamental P1={P1:.2f} W, mean {Pm:.2f} W")
for Gm in [0.02,0.15]:
    for f in [0.05,0.1,0.2]:
        w=2*np.pi*f; amp=P1/np.sqrt(Gm**2+(w*Cclamp)**2)
        print(f"  G_mount={Gm} W/K f={f}: mean rise={Pm/Gm:.0f} K, swing amplitude={amp:.2f} K, tau={Cclamp/Gm:.0f} s")
kAl=200; A=3e-3*3e-3; Lp=12e-3; print(f"Al post 3x3 mm, 12 mm long: G={kAl*A/Lp:.2f} W/K")
print("== 8. Wien's law and diffraction (NANO 117 PS2, PHYS 2C optics)")
lmax=2898e-6/T; print(f"lambda_max={lmax*1e6:.1f} um -> LWIR 8-14 um camera")
for N in [1.0,1.5]: print(f"  Airy radius 1.22*lambda*N (lambda=10um, N={N}) = {1.22*10*N:.0f} um")
print("== 9. Noise averaging (statistics; sigma/sqrt(N))")
NETD=0.05; fps=9; cyc=10
for f in [0.1,0.05]:
    Nf=fps*cyc/f; print(f"  f={f}: {Nf:.0f} frames, noise {NETD/np.sqrt(Nf)*1e3:.1f} mK; signal at 3 L_d with 1 K swing: {np.exp(-3)*1e3:.0f} mK")
print("== 10. Kinetic theory k=(1/3)C v Lambda + grain boundaries (NANO 117 + 158)")
vL,vT=11000,6300; v=(3/(1/vL**3+2/vT**3))**(1/3); C=rhoA*cA
Lb=3*285/(C*v); print(f"v_avg={v:.0f} m/s, gray-model bulk MFP={Lb*1e9:.0f} nm")
for dg in [1e-9,2e-9,5e-9,20e-9]:
    Le=1/(1/Lb+1/dg); print(f"  grain {dg*1e9:.0f} nm: Lambda={Le*1e9:.1f} nm, k~{C*v*Le/3:.0f} W/mK")
