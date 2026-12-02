import numpy as np
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "DejaVu Sans"

q, e0 = 1.602e-19, 8.854e-12      
kB = 8.617e-5                    
T = 300.0
kT = kB * T

n_side = dict(Eg=1.80,  chi=3.74, eps=12.2, Nc=6e17, Nd=1e17)   # n-AlGaAs
p_side = dict(Eg=1.424, chi=4.07, eps=12.9, Nv=9e18, Na=1e16)   # p-GaAs


def solve(V=0.0):
    n, p = n_side, p_side
    Ec_Ef_n = kT * np.log(n["Nc"] / n["Nd"])
    Ef_Ev_p = kT * np.log(p["Nv"] / p["Na"])

    phi_n = n["chi"] + Ec_Ef_n
    phi_p = p["chi"] + p["Eg"] - Ef_Ev_p
    Vbi = phi_p - phi_n
    dEc = p["chi"] - n["chi"]
    dEv = (n["chi"] + n["Eg"]) - (p["chi"] + p["Eg"])

    Vt = Vbi - V
    en, ep = n["eps"] * e0, p["eps"] * e0
    Nd, Na = n["Nd"] * 1e6, p["Na"] * 1e6          # м^-3

    Vn = Vt * ep * Na / (ep * Na + en * Nd)
    Vp = Vt - Vn
    xn = np.sqrt(2 * en * Vn / (q * Nd))
    xp = np.sqrt(2 * ep * Vp / (q * Na))
    return dict(Vbi=Vbi, Vt=Vt, dEc=dEc, dEv=dEv, xn=xn, xp=xp,
                Vn=Vn, Vp=Vp, Ef_Ev_p=Ef_Ev_p)


def bands(V=0.0, N=2000):
    r = solve(V)
    n, p = n_side, p_side
    xn, xp = r["xn"], r["xp"]
    x = np.linspace(-3 * xp, 3 * xn, N)

    Nd, Na = n["Nd"] * 1e6, p["Na"] * 1e6
    en, ep = n["eps"] * e0, p["eps"] * e0

    psi = np.zeros_like(x)
    mp = (x >= -xp) & (x <= 0)
    mn = (x > 0) & (x <= xn)
    psi[mp] = q * Na * (x[mp] + xp) ** 2 / (2 * ep)
    psi[mn] = r["Vt"] - q * Nd * (xn - x[mn]) ** 2 / (2 * en)
    psi[x > xn] = r["Vt"]

    Ec = -psi + np.where(x > 0, r["dEc"], 0.0)
    Eg = np.where(x <= 0, p["Eg"], n["Eg"])
    Ev = Ec - Eg
    Ef = np.full_like(x, Ev[0] + r["Ef_Ev_p"])
    return x * 1e9, Ec, Ev, Ef, r


def plot_bands(voltages=(0.0,)):
    fig, axes = plt.subplots(1, len(voltages), figsize=(7 * len(voltages), 5),
                             squeeze=False)
    for ax, V in zip(axes[0], voltages):
        x, Ec, Ev, Ef, r = bands(V)
        ax.plot(x, Ec, "b", lw=2, label="$E_c$")
        ax.plot(x, Ev, "r", lw=2, label="$E_v$")
        ax.plot(x, Ef, "k--", lw=1.2, label="$E_F$")
        ax.axvline(0, color="gray", ls=":", lw=1)
        ax.axvspan(-r["xp"] * 1e9, r["xn"] * 1e9, color="yellow", alpha=0.15,
                   label="SCR")
        ax.set_xlabel("x, nm")
        ax.set_ylabel("Energy, eV")
        ax.set_title(f"p-GaAs / n-AlGaAs, V = {V:.2f} V, T = {T:.0f} К\n"
                     f"$V_{{bi}}$ = {r['Vbi']:.3f} V, "
                     f"$\\Delta E_c$ = {r['dEc']:.3f} eV, "
                     f"$\\Delta E_v$ = {r['dEv']:.3f} eV", fontsize=10)
        ax.grid(alpha=0.3)
        ax.legend()
    plt.tight_layout()
    plt.savefig("heterojunction_bands.png", dpi=200)
    plt.show()


if __name__ == "__main__":
    r = solve(0.0)
    print(f"Vbi = {r['Vbi']:.3f} В | xn = {r['xn']*1e9:.1f} nm | "
          f"xp = {r['xp']*1e9:.1f} nm")
    plot_bands(voltages=(0.0,))


