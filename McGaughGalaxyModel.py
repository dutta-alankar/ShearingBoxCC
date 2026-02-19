import numpy as np
from scipy.special import i0, i1, k0, k1

class McGaughGalaxyModel:
    def __init__(self):
        # Constants
        self.G = 4.30091e-6  # Gravitational constant in kpc (km/s)^2 / M_sun
        self.a0 = 3703.2     # MOND acceleration scale in (km/s)^2 / kpc (~1.2e-10 m/s^2)

        # Model Parameters (Approximate values from McGaugh 2018/2019)
        self.R0 = 8.122      # Galactocentric distance of the Sun (kpc)
        self.V0 = 233.3      # Circular velocity at the Sun (km/s)
        self.M_bulge = 1.1e10 # Bulge mass (M_sun)
        self.M_disk = 4.67e10 # Tuned stellar disk mass (M_sun)
        self.R_d = 2.15      # Stellar disk scale length (kpc)
        self.a_bulge = 0.7   # Bulge scale radius (kpc)
        self.M_gas = 1.2e10  # Total gas mass (M_sun)
        self.R_g = 7.0       # Gas disk scale length (extended)

    def v_bulge(self, r, M, a):
        """Hernquist profile velocity."""
        return np.sqrt(self.G * M * r / (r + a)**2)

    def v_disk(self, r, M, Rd):
        """Freeman exponential disk velocity."""
        y = np.clip(r / (2 * Rd), 1e-10, 100)
        term = i0(y) * k0(y) - i1(y) * k1(y)
        return np.sqrt((2 * self.G * M / Rd) * (y**2) * np.maximum(term, 0))

    def get_rotation_curve(self, r):
        # Newtonian velocities of components
        vb = self.v_bulge(r, self.M_bulge, self.a_bulge)
        vd = self.v_disk(r, self.M_disk, self.R_d)
        vg = self.v_disk(r, self.M_gas, self.R_g)
        v_bar = np.sqrt(vb**2 + vd**2 + vg**2) # Total baryonic velocity
        
        # MOND / RAR Transformation
        gn = v_bar**2 / r
        g_obs = gn / (1.0 - np.exp(-np.sqrt(np.maximum(gn, 1e-20) / self.a0)))
        v_total = np.sqrt(r * g_obs)
        
        return vb, vd, vg, v_bar, v_total

    def get_q(self, r):
        """
        Calculates the shear parameter q at radius r.
        q = -d(ln Omega)/d(ln R) = 1 - (R/V) * (dV/dR)
        """
        if r <= 0: return 0
        # Numerical derivative using a 1% step
        dr = r * 0.01 
        v_high = self.get_v_total(r + dr)
        v_low = self.get_v_total(r - dr)
        dv_dr = (v_high - v_low) / (2 * dr)
        
        v_c = self.get_v_total(r)
        q = 1 - (r / v_c) * dv_dr
        return q

    def get_v_total(self, r):
        vb, vd, vg, vbar, v_total = self.get_rotation_curve(r)
        return v_total
    
    def get_omega(self, r):
        v_total = self.get_v_total(r)
        return v_total / r if r > 0 else 0

if __name__=="__main__":
    import matplotlib.pyplot as plt
    # Example Usage:
    model = McGaughGalaxyModel()
    r_query = model.R0 # Solar radius
    vb, vd, vg, vbar, v_total_at_r_query = model.get_rotation_curve(r_query)
    omega_at_r_query = model.get_omega(r_query)
    q_at_r_query = model.get_q(r_query)

    print(f"McGaugh Model Analysis at R = {r_query} kpc")
    print("--------------------------------------------")
    print(f"Circular Velocity (Vc): {v_total_at_r_query:.4f} km/s")
    print(f"Angular Velocity (Omega): {omega_at_r_query:.4f} km/s/kpc")
    print(f"Shear Parameter (q):      {q_at_r_query:.4f}")


    # Generate Curve
    r_range = np.logspace(-1, 2, 500) # 0.1 to 100 kpc
    vb, vd, vg, vbar, v_mcgaugh = model.get_rotation_curve(r_range)

    # Plotting
    plt.figure(figsize=(10, 6))
    plt.plot(r_range, v_mcgaugh, 'k-', lw=2.5, label='McGaugh Model (Baryons + RAR)')
    plt.plot(r_range, vbar, 'r--', alpha=0.7, label='Newtonian (Baryons Only)')
    plt.plot(r_range, vb, 'g:', label='Bulge')
    plt.plot(r_range, vd, 'b:', label='Stellar Disk')
    plt.plot(r_range, vg, 'c:', label='Gas')

    plt.axvline(model.R0, color='gray', ls='--', alpha=0.5, label=f'Sun ($R_0$={model.R0} kpc)')
    plt.xscale('log')
    plt.xlim(0.1, 100)
    plt.ylim(0, 300)
    plt.xlabel('Radius R (kpc)')
    plt.ylabel('Circular Velocity Vc (km/s)')
    plt.title('Milky Way Rotation Curve: McGaugh Model (2018)')
    plt.legend()
    plt.grid(True, which='both', alpha=0.2)
    plt.show()
