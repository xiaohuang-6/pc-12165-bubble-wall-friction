# Microphysical Friction on Expanding Bubble Walls: Exact Kinetic Limits, Characteristic Regularization, and Audit of `solve.cpp` (`PC-12165`)

**Status:** Partial result toward `PC-12165` (`PC-012165`, *cosmology / inflation-and-the-early-universe*, *research_frontier*).  
**Scope:** Exact theorems for the planar relativistic Boltzmann kinetic equation of a mass-varying fermion ($g = 12$, $m^2(z) = m_0^2 + \Delta m^2 h(z)^2$, $m_0^2 = 0.2\,T^2$, $\Delta m^2 = 2\,T^2$, $T = 1$ units), a corrected $(E, p_\perp)$-conserving relaxation-time approximation (RTA) solver, and a complete audit of the bundled `solve.cpp` code and all 4 archived shards (`results_0.json.gz`–`results_3.json.gz`, `8,192` realizations).

`PC-12165` remains **open**: neither Theorems 1–4 nor the single-species RTA solver supply model-specific $2 \to 2$ collision matrices, all-orders $1 \to N$ transition-radiation friction, coupled energy–momentum-conserving scalar–fluid wall profiles, or the acceleration at the typical collision radius.

---

## Model Setup

Consider a stationary planar bubble wall in the wall rest frame separating the symmetric phase ($z \to -\infty$, $h \to 0$, $m = m_0$) from the broken phase ($z \to +\infty$, $h \to 1$, $m = m_1 = \sqrt{m_0^2 + \Delta m^2}$), with the plasma flowing along $+z$ at speed $v \in (0, 1)$ and Lorentz factor $\gamma = (1 - v^2)^{-1/2}$. The bundled solver sets:
$$h(z) = \frac{1}{2}\!\left[1 + \tanh\!\left(\xi + 0.18\,e^{-\xi^2}\right)\right], \qquad \xi = \frac{z}{L}, \qquad m^2(z) = 2 h(z)^2 + 0.2, \qquad g = 12, \qquad T = 1.$$
The local equilibrium Fermi–Dirac distribution is $f_0(z, \mathbf{p}) = \left[\exp\!\left(\gamma(E - v p_z)/T(z)\right) + 1\right]^{-1}$ with $E = \sqrt{p_\perp^2 + p_z^2 + m^2(z)}$. The kinetic friction pressure opposing bubble expansion into $z < 0$ is
$$P_{\mathrm{fric}}(v) = g \int_{-\infty}^{\infty} dz \int \frac{d^3p}{(2\pi)^3}\,\frac{1}{2E}\frac{dm^2}{dz}\,\delta f(z, \mathbf{p}), \qquad \delta f = f - f_0.$$

---

## Theorem 1 — Exact Wall-Frame Liouville Operator, Regularized $(E, p_\perp)$ Characteristics, and Equilibrium Pressure Invariance

1. **Liouville source identity.** Applying the planar stationary Liouville operator $\mathcal{L} = \frac{p_z}{E}\partial_z - \frac{1}{2E}\frac{dm^2}{dz}\partial_{p_z}$ to $f_0(z, \mathbf{p})$ gives exact cancellation of the $\frac{p_z}{2E^2}\frac{dm^2}{dz}$ terms:
   $$\mathcal{L}[f_0] = -f_0(1-f_0)\frac{\gamma v}{2 E T}\frac{dm^2}{dz} + f_0(1-f_0)\frac{p_z}{E}\frac{\gamma(E - v p_z)}{T^2}\frac{dT}{dz}.$$
   *Proof.* Using $f_0'(u) = -f_0(1-f_0)$ for $u = \gamma(E - vp_z)/T$, $\partial_z E = \frac{1}{2E}\frac{dm^2}{dz}$, and $\partial_{p_z} E = \frac{p_z}{E}$,
   $$\frac{p_z}{E}\frac{\partial f_0}{\partial z} - \frac{1}{2E}\frac{dm^2}{dz}\frac{\partial f_0}{\partial p_z} = -f_0(1-f_0)\frac{\gamma}{T}\left[\frac{p_z}{2E^2}\frac{dm^2}{dz} - \frac{1}{2E}\frac{dm^2}{dz}\left(\frac{p_z}{E} - v\right)\right] + f_0(1-f_0)\frac{p_z}{E}\frac{\gamma(E - vp_z)}{T^2}\frac{dT}{dz}.$$
   The first two bracketed terms cancel identically, verified symbolically in `sympy` (residual `0`) and by central finite differences in `verify.py`. $\square$

2. **Monotonicity and unique turning points.** Let $\phi(\xi) = \xi + 0.18\,e^{-\xi^2}$. Its derivative $\phi'(\xi) = 1 - \frac{9}{25}\xi e^{-\xi^2}$ attains its global minimum at $\xi = 1/\sqrt{2}$:
   $$\min_{\xi \in \mathbb{R}} \phi'(\xi) = 1 - \frac{9\sqrt{2}}{50}e^{-1/2} \in \left[0.845602500707072776633565864570 \pm 1.80\times 10^{-31}\right] > 0.$$
   Hence $h(z)$ and $m^2(z)$ are strictly increasing on $\mathbb{R}$, so every particle with $m_0^2 < E^2 - p_\perp^2 < m_1^2$ possesses a unique classical turning point $z_{\mathrm{turn}}$ satisfying $m^2(z_{\mathrm{turn}}) = E^2 - p_\perp^2$.

3. **Regularized characteristic ODE.** Along collisionless trajectories, $E$ and $p_\perp$ are conserved, and $u(z) = |p_z(z)| = \sqrt{E^2 - p_\perp^2 - m^2(z)}$ satisfies $2u\,du/dz = -dm^2/dz$. Setting $s = \mathrm{sgn}(p_z) \in \{+1, -1\}$, the RTA Boltzmann equation $\mathcal{L}[f] = -(f - f_0)/\tau$ becomes
   $$-s\,\frac{dm^2/dz}{2E}\frac{df}{du} + \frac{f - f_0(E, s u)}{\tau} = 0,$$
   with specular reflection $f(u=0, s=-1) = f(u=0, s=+1)$ for reflected modes ($E^2 - p_\perp^2 < m_1^2$) and equilibrium inflow $f(z = -\infty, s=+1) = f_0$, $f(z = +\infty, s=-1) = f_0$. Changing measure using $p_\perp dp_\perp dp_z = p_\perp dp_\perp \frac{E}{u}\,dE$ eliminates the turning-point $1/u$ singularity identically:
   $$\frac{1}{2}\frac{dm^2}{dz}\frac{dz}{u(z)} = -du, \qquad P_{\mathrm{fric}} = g \int \frac{p_\perp dp_\perp dE}{4\pi^2} \sum_{s = \pm 1} \int |du|\,\delta f(u, s).$$

4. **Lorentz-invariant equilibrium baseline.** For spatially uniform $T$, since $\frac{d^3p}{E} = \frac{d^3p'}{E'}$ is Lorentz invariant,
   $$P_{\mathrm{eq}}(v) = g \int_{-\infty}^\infty dz \int \frac{d^3p}{(2\pi)^3}\,\frac{1}{2E}\frac{dm^2}{dz}\,f_0\!\left(\frac{\gamma(E - vp_z)}{T}\right) = V_T(m_1, T) - V_T(m_0, T) \equiv \Delta V_T(T)$$
   is strictly independent of $v$, where $V_T(m, T) = -\frac{g T}{2\pi^2}\int_0^\infty p^2 \ln\!\left(1 + e^{-\sqrt{p^2+m^2}/T}\right) dp$. At `m0^2 = 0.2, m1^2 = 2.2, g = 12, T = 1`, 80-digit outward-rounded `python-flint` `arb` quadrature yields:
   - $V_T(m_0) = -1.10468997463042962696139782354 \pm 2.96\times 10^{-30}$,
   - $V_T(m_1) = -0.784581501519449760805670518692 \pm 4.06\times 10^{-31}$,
   - $\Delta V_T = 0.320108473110979866155727304845 \pm 3.57\times 10^{-31}$.

   Consequently $P_{\mathrm{fric}}(v) = P_{\mathrm{total}}(v) - \Delta V_T(T)$ vanishes identically at $v = 0$.

---

## Theorem 2 — Exact Free-Streaming ($\tau \to \infty$) Bödeker–Moore `1→1` Limit, Thermal-Mass Suppression, and Reflection Overshoot

In the collisionless limit $\tau \to \infty$ (uniform $T$), every trajectory preserves $f = f_0^{\mathrm{in}}$. Boosting the incoming fluxes to their respective plasma rest frames gives the exact closed-form `1→1` total wall pressure $P_{\mathrm{total}}^{\mathrm{ball}}(v) = P_{\mathrm{refl}}(v) + P_{\mathrm{tr,sym}}(v) + P_{\mathrm{tr,brk}}(v)$:
- **Reflected (from $z=-\infty$, $0 < p_z < \sqrt{\Delta m^2}$):** momentum transfer $\Delta p_z = 2p_z$,
- **Transmitted (from $z=-\infty$, $p_z \ge \sqrt{\Delta m^2}$):** $\Delta p_z = p_z - \sqrt{p_z^2 - \Delta m^2}$,
- **Transmitted (from $z=+\infty$, $p_{z,1} < 0$):** $\Delta p_z = \sqrt{p_{z,1}^2 + \Delta m^2} - |p_{z,1}|$,

each weighted by $g\frac{d^3p'}{(2\pi)^3} f_0(E'/T)\,\gamma|v + p_z'/E'|$ with $p_z = \gamma(p_z' + vE')$.

1. **Ultra-relativistic Bödeker–Moore limit ($\gamma \to \infty$).** Reflected and broken-phase incoming terms vanish as $\gamma \to \infty$, while for transmitted symmetric-phase modes $\Delta p_z = \frac{\Delta m^2}{p_z + \sqrt{p_z^2 - \Delta m^2}} \to \frac{\Delta m^2}{2p_z}$ and $\frac{d^3p}{E} = \frac{d^3p'}{E'}$, yielding (Bödeker & Moore 2009, `arXiv:0903.4099`):
   $$\lim_{v \to 1} P_{\mathrm{total}}^{\mathrm{ball}}(v) = P_{\mathrm{BM}}(m_0, \Delta m^2, T) = \frac{g\,\Delta m^2}{4\pi^2}\int_0^\infty \frac{p'^2\,dp'}{\sqrt{p'^2 + m_0^2}\left(e^{\sqrt{p'^2+m_0^2}/T} + 1\right)}.$$
   For $m_0 = 0$, using $\int_0^\infty \frac{x\,dx}{e^x + 1} = \frac{\pi^2}{12}$ (verified by `arb` to $\pm 7.52\times 10^{-42}$), this reduces to the fermion Bödeker–Moore law $P_{\mathrm{BM}}(0) = \frac{g\,\Delta m^2 T^2}{48}$ (`= 0.5` for $g=12, \Delta m^2=2, T=1$; compare bosons $\frac{g\,\Delta m^2 T^2}{24}$).

2. **Exact thermal-mass suppression.** For $m_0^2 = 0.2\,T^2$, `arb` quadrature gives:
   - $P_{\mathrm{BM}}(m_0^2 = 0.2) = 0.442770098404058329535899540179 \pm 2.26\times 10^{-31}$,
   - $P_{\mathrm{BM}}(m_0^2 = 0.2) / P_{\mathrm{BM}}(0) = 0.885540196808116659071799080358 \pm 4.52\times 10^{-31}$ (**$-11.4460\%$ suppression**, illustrating the thermal-mass sensitivity emphasized in `arXiv:2607.14867`),
   - $P_{\mathrm{fric}}^{\mathrm{ball}}(v \to 1) = P_{\mathrm{BM}} - \Delta V_T = 0.122661625293078463380172235334 \pm 1.31\times 10^{-31}$.

3. **Non-monotonic reflection overshoot.** Because $P_{\mathrm{refl}}(v)$ rises before shutting off at high $\gamma$, $P_{\mathrm{total}}^{\mathrm{ball}}(v)$ is **non-monotonic** in $v$: at $m_0^2 = 0.2, \Delta m^2 = 2, g = 12, T = 1$, it attains a global maximum $P_{\max} = 0.4872641923$ at $v^* = 0.91274643$ ($\gamma^* = 2.44782$, $P_{\mathrm{refl}} = 0.1141558004$), exceeding the $\gamma \to \infty$ Bödeker–Moore asymptote by **$+10.0490\%$**, then relaxes downward to $P_{\mathrm{BM}}$ ($P_{\mathrm{total}}^{\mathrm{ball}}(0.999999) = 0.4427723$).

4. **Asymptotic reflection decay: massless power law vs massive exponential cutoff.**
   - For $m_0 = 0$, substituting $s = \gamma p'(v + \mu') \in [0, \sqrt{\Delta m^2}]$ in $P_{\mathrm{refl}}$ yields the exact leading $1/\gamma$ law:
     $$P_{\mathrm{refl}}(m_0 = 0) \sim \frac{g\,(\Delta m^2)^{3/2}\,T \ln 2}{6\pi^2\,\gamma} = \frac{0.3972836615}{\gamma} \qquad (\gamma \to \infty).$$
     Numerically, $\gamma P_{\mathrm{refl}}(0)$ equals `0.38229` ($\gamma=10$), `0.38971` ($\gamma=20$), `0.39357` ($\gamma=40$), `0.39538` ($\gamma=80$), and `0.39601` ($\gamma=120$).
   - For $m_0 > 0$, reflection requires $\gamma(E_0 - v p') \le \sqrt{\Delta m^2}$, imposing a kinematic lower momentum threshold $p' \gtrsim \frac{\gamma m_0^2}{2\sqrt{\Delta m^2}}$ and yielding **exponential suppression** $P_{\mathrm{refl}} \propto \exp\!\left(-\frac{\gamma m_0^2}{2 T \sqrt{\Delta m^2}}\right)$: at $m_0^2 = 0.2$, $P_{\mathrm{refl}}$ drops from $5.06\times 10^{-2}$ ($\gamma=5$) to $4.36\times 10^{-4}$ ($\gamma=40$), $9.70\times 10^{-6}$ ($\gamma=80$), and $3.05\times 10^{-7}$ ($\gamma=120$).

---

## Theorem 3 — Exact Relativistic Diffusive Limit ($\tau \ll L$) and Straight-Line Grazing Divergence

1. **Relativistic diffusive-RTA pressure (all $v \in (0, 1)$).** When $\tau \ll L$, $\delta f = \tau\,\frac{\gamma v}{2ET}\frac{dm^2}{dz}f_0(1-f_0) + \mathcal{O}(\tau^2/L^2)$. Boosting $\frac{d^3p}{E^2} = \frac{d^3p'}{E'\gamma(E'+vp_z')}$ cancels the explicit $\gamma$ factor identically and integrates over $\mu' \in [-1, 1]$ in closed form:
   $$P_{\mathrm{fric}}^{\mathrm{diff}}(v, \tau) = \frac{g\tau}{4T}\int_{-\infty}^\infty dz \left(\frac{dm^2}{dz}\right)^2 \int_0^\infty \frac{p'^2\,dp'}{2\pi^2}\,\frac{f_0(1-f_0)}{E'^2}\,\frac{\operatorname{artanh}(v p'/E')}{p'/E'}.$$
   - For $L = 8$ and $v \ll 1$, $P_{\mathrm{fric}}^{\mathrm{diff}} = \eta_{\mathrm{diff}} v$ with $\eta_{\mathrm{diff}}/\tau = 0.006022075990$ (truncated `[-5, 5]`: `0.006022075908`, tail `8.18e-11`).
   - Because $m(z) \ge m_0 > 0$, $\beta' = p'/E' < 1$ everywhere, so $P_{\mathrm{fric}}^{\mathrm{diff}}(v, \tau)$ **remains finite as $v \to 1$**, saturating at $P_{\mathrm{fric}}^{\mathrm{diff}}(1, 1) = 0.0097703174$ ($L = 8$).
   - The full bent-trajectory $(E, p_\perp)$-conserving RTA solver agrees with $P_{\mathrm{fric}}^{\mathrm{diff}}$ at $\tau = 0.05$ across every tested speed (`v = 0.032`: `0.0000096` vs `0.0000096`; `v = 0.48`: `0.0001528` vs `0.0001534`; `v = 0.96`: `0.0004251` vs `0.0004245`; `v = 0.999`: `0.0004872` vs `0.0004862`).

2. **Exact $\ln(\tau/L)$ divergence of force-free (straight-line) linearized RTA.** Dropping the Liouville force term $-\frac{1}{2E}\frac{dm^2}{dz}\partial_{p_z}\delta f$ freezes $p$ and $\mu = |p_z|/p$ along trajectories while $m^2(z)$ and $E(z) = \sqrt{p^2 + m^2(z)}$ still vary across the wall. For grazing modes $\mu \to 0^+$, the inverse streaming velocity $v_z^{-1} = s E(z')/(\mu p)$ cancels the $1/E(z')$ factor in the source term while the $1/E(z)$ factor in the pressure integral remains, producing a **logarithmic divergence** as $\tau/L \to \infty$ (instead of saturating at $P_{\mathrm{BM}} - \Delta V_T$):
   $$P_{\mathrm{straight}}(v, \tau) = C_{\log}(v)\ln(\tau/L) + \mathcal{O}(1),$$
   $$C_{\log}(v) = \frac{g}{4\pi^2}\int_0^\infty p\,dp\,\bigl[E_1(p) - E_0(p)\bigr]\,\frac{\gamma v}{2T}\int_{m_0^2}^{m_1^2} dm^2\,f_0\!\left(\frac{\gamma E}{T}\right)\!\left[1 - f_0\!\left(\frac{\gamma E}{T}\right)\right],$$
   where $E_i(p) = \sqrt{p^2 + m_i^2}$ and $E = \sqrt{p^2 + m^2}$. Substituting $y = \gamma E/T$ ($dm^2 = 2 T^2 y\,dy/\gamma^2$) evaluates the inner integral in closed form:
   $$C_{\log}(v) = \frac{g v T}{4\pi^2 \gamma}\int_0^\infty p\,dp\,\bigl[E_1(p) - E_0(p)\bigr]\!\left[y_0 f_0(y_0) - y_1 f_0(y_1) + \ln\!\left(\frac{1 + e^{-y_0}}{1 + e^{-y_1}}\right)\right], \qquad y_i = \frac{\gamma E_i(p)}{T}.$$
   *Proof.* In the force-free RTA equation $\frac{s\mu p}{E(z)}\partial_z \delta f + \delta f/\tau = S(z, p, \mu, s) \equiv \frac{\gamma v}{2E(z)T}\frac{dm^2}{dz}f_0(1-f_0)$ (uniform $T$), integrating along straight lines with vanishing inflow yields
   $$\delta f(z, p, \mu, +1) = \frac{1}{\mu p}\int_{-\infty}^z dz'\,e^{-D(z,z';p)/(\tau\mu)} E(z') S(z', p, \mu, +1), \qquad D(z, z'; p) = \frac{1}{p}\!\left|\int_{z'}^z E(z'')\,dz''\right|,$$
   and symmetrically $\int_z^\infty dz'$ for $s = -1$. The factor $E(z')$ cancels $1/E(z')$ inside $S(z')$, while $1/p$ cancels one power of $p$ in $p^2 dp$. As $\tau/L \to \infty$, $\int_0^1 \frac{d\mu}{\mu} e^{-D/(\tau\mu)} f_0(1-f_0) = f_0(\gamma E(z')/T)[1 - f_0(\gamma E(z')/T)]\ln(\tau/L) + \mathcal{O}(1)$ for every fixed $(z, z', p, s)$. Inserting $\delta f$ into $P_{\mathrm{straight}} = g\int dz \int_0^\infty \frac{p^2 dp}{4\pi^2}\int_0^1 d\mu \sum_{s=\pm 1}\frac{1}{2E(z)}\frac{dm^2}{dz}(z)\,\delta f$ and combining $z' < z$ ($s=+1$) with $z' > z$ ($s=-1$) factorizes the double spatial integral over $\mathbb{R}^2$:
   $$C_{\log}(v) = \frac{g}{4\pi^2}\int_0^\infty p\,dp\left[\int_{-\infty}^\infty dz\,\frac{1}{2E(z)}\frac{dm^2}{dz}(z)\right]\!\left[\frac{\gamma v}{2T}\int_{-\infty}^\infty dz'\,\frac{dm^2}{dz'}(z')\,f_0\!\left(\frac{\gamma E(z')}{T}\right)\!\left(1 - f_0\!\left(\frac{\gamma E(z')}{T}\right)\right)\right].$$
   Since $p$ is conserved, $\frac{1}{2E(z)}\frac{dm^2}{dz} = \frac{dE}{dz}$ integrates to $E_1(p) - E_0(p)$, and strict monotonicity of $m^2(z')$ (Theorem 1.2) converts the $z'$ integral to $m^2 \in [m_0^2, m_1^2]$. Finally, $\frac{d}{dy}[-y f_0(y) - \ln(1+e^{-y})] = y f_0(1-f_0)$ yields the closed-form inner bracket. (Replacing $1/E(z)$ by $1/E(z')$ is invalid here because $E(z)$ is not conserved without the force term; that erroneous substitution had previously produced `0.0343342423` at $v=0.48$ and `0.0260143197` at $v=0.90$.)

   At $T = 1$, high-precision piecewise Gauss–Legendre quadrature gives $C_{\log}(0.48) = 0.0337594470$ and $C_{\log}(0.90) = 0.0240775764$ (matching direct 2D quadrature to $< 10^{-16}$). Numerical verification of the slope $dP/d(\ln\tau)$ with log-clustered $\mu$ quadrature confirms both the grid convergence of `solve.cpp`'s end-of-cell update and the continuum asymptote:
   - Using `solve.cpp`'s end-of-cell rule on $\xi \in [-5, 5]$ at $v = 0.48$ ($\tau = 10^6 \to 10^7$): `0.03427574` ($N = 256$), `0.03401495` ($N = 512$), `0.03388460` ($N = 1024$), and `0.03381946` ($N = 2048$), converging at $\mathcal{O}(1/N)$ to the cell-averaged update on $\xi \in [-5, 5]$: `0.03375486` ($N = 256$), `0.03375442` ($N = 512$), `0.03375436` ($N = 1024$, at $\tau = 10^7 \to 10^8$; the `-5.0e-6` residual equals the $\xi \in [-5, 5]$ box-truncation value `0.03375443 - 0.03375945`).
   - On $\xi \in [-8, 8]$ with analytic wall gradient and cell-averaged integration ($N = 256$, $v = 0.48$), $dP/d(\ln\tau)$ equals `0.03279877` ($10^2\to 10^3$), `0.03366144` ($10^3\to 10^4$), `0.03374975` ($10^4\to 10^5$), `0.03375848` ($10^5\to 10^6$), `0.03375934` ($10^6\to 10^7$), and `0.03375942` ($10^7\to 10^8$; error `-3.1e-8`). At $v = 0.90$ ($\xi \in [-5, 5]$, cell-averaged, $N = 512$, $\tau = 10^7\to 10^8$), the slope is `0.02407545` (vs truncated exact `0.02407486` and continuum `0.02407758`). $\square$

---

## Theorem 4 — Forensic Audit of `solve.cpp`, Archived Production Shards, and Corrected Force Balance

All 4 archived production shards (`results_0.json.gz`–`results_3.json.gz`, `8,192` total runs, `failed = 0`) and `solve.cpp` (`4,632` B) are preserved losslessly under [`data/`](data/) (see [`data/manifest.json`](data/manifest.json) for SHA-256 digests). Pure-stdlib re-execution of `solve.cpp` reproduces all 8 control cases at `rep = 0` to `max |diff| = 4.845e-10` (consistent with `setprecision(9)` printing).

### Archive Summary (`1,024` realizations per case, $\tau \in [1.000650, 3.998733]$, mean $2.486642$)

| Case | $(a,b)$ | $\alpha$ | `kinetic[29]` ($v=0.96$) | `opp[29]` | `kin/opp` @ $0.96$ | `firstBalance` histogram |
|---:|:---:|---:|---:|---:|---:|:---|
| 0 | (0,0) | 0.025 | `0.015488 ± 0.005038` | `0.015488` | `100.00%` | `{-1: 1024}` |
| 1 | (1,0) | 0.050 | `0.015488 ± 0.005038` | `0.015488` | `100.00%` | `{-1: 1024}` |
| 2 | (2,0) | 0.075 | `0.015488 ± 0.005038` | `0.015488` | `100.00%` | `{-1: 1024}` |
| 3 | (3,0) | 0.100 | `0.015488 ± 0.005038` | `0.015488` | `100.00%` | `{-1: 1024}` |
| 4 | (0,1) | 0.025 | `0.015755 ± 0.005121` | `0.107915` | `14.41%` | `{0.416: 336, 0.448: 437, 0.480: 251}` |
| 5 | (1,1) | 0.050 | `0.016018 ± 0.005202` | `0.108178` | `14.61%` | `{0.608: 210, 0.640: 430, 0.672: 361, 0.704: 23}` |
| 6 | (2,1) | 0.075 | `0.016278 ± 0.005282` | `0.108438` | `14.81%` | `{0.768: 347, 0.800: 381, 0.832: 296}` |
| 7 | (3,1) | 0.100 | `0.016534 ± 0.005362` | `0.108694` | `15.00%` | `{-1: 55, 0.896: 351, 0.928: 347, 0.960: 271}` |

### Concrete Defects and Clarifications in `solve.cpp`

1. **Defect 1 (Severe quadrature truncation & correlation — lines 90, 99):** `mu` is restricted to `[0.02, 0.98]` via a 1D Kronecker golden-ratio sequence correlated with `p` at `J = 64`, and wall-frame momentum is truncated at `p_max = 12 T`. This excises the Lorentz-beamed forward cone ($1 - \mu \sim \frac{1}{2\gamma^2}$) and boosted thermal tail ($p \sim 2\gamma T$). For `case = 0, rep = 0` ($\tau = 3.88239375, L = 8$):
   - $v = 0.960$ ($\gamma = 3.57$): `solve.cpp` gives `0.023336` vs converged straight-line `GL2D` (`pmax=40, 64×64, N=256`) `0.029989` (**$-22.2\%$**) and bent-trajectory RTA (`48×48×48`) `0.030952` (**$-24.6\%$**).
   - $v = 0.990$ ($\gamma = 7.09$): `solve.cpp` gives `0.015020` vs straight-line `GL2D` `0.032535` (**$-53.8\%$**) and bent-trajectory RTA (`32×32×32`) `0.033943` (**$-55.7\%$**).
   - $v = 0.999$ ($\gamma = 22.37$): `solve.cpp` collapses to `0.000913` vs bent-trajectory RTA `0.035089` (**$38.4\times$ underprediction, $-97.4\%$**).
2. **Defect 2 (Missing Liouville force $-\frac{1}{2E}\frac{dm^2}{dz}\partial_{p_z}\delta f$):** Eliminates specular reflection and momentum slowing, producing the unphysical $\ln(\tau/L)$ divergence (Theorem 3) and a `3.1%` residual error even at $\tau = 3.88, L = 8, v = 0.96$.
3. **Defect 3 (Missing $dT/dz$ Liouville source term when `heat = 1` — lines 95–97):** `T(z) = 1 + heat*alpha*h(z)*v` varies across the wall, yet the $-\frac{p_z}{E}\frac{\gamma(E-vp_z)}{T^2}\frac{dT}{dz}f_0(1-f_0)$ term from Theorem 1 is omitted. Because the forward-beamed Boltzmann tail scales as $p \sim (1+v)\gamma T$ (reaching $7.0\,T$ at $v = 0.960$, with the $dT/dz$ source carrying an additional $\gamma(E-vp_z)/T$ factor), resolving the ratio requires high momentum cutoffs ($p_{\max} \ge 100\,T$ at $v = 0.960$). Using cell-averaged exponential integration in the force-free straight-line RTA solver (`alpha = 0.10, heat = 1, tau = 3.88239375, L = 8`, $\xi \in [-6, 6]$, $N = 512$, analytic wall gradient, piecewise Gauss–Legendre $p$ and grazing/forward-clustered $\mu$, converged to $< 10^{-4}$ relative in $p_{\max}$ and $N$), omitting $dT/dz$ overpredicts the kinetic pressure by **`+4.60%`** ($v=0.032$, $p_{\max}=60\,T$: `0.00071052` vs `0.00067925`), **`+30.03%`** ($v=0.480$, $p_{\max}=60\,T$: `0.01153878` vs `0.00887368`), **`+66.02%`** ($v=0.896$, $p_{\max}=120\,T$: `0.02709128` vs `0.01631763`), and **`+71.09%`** ($v=0.960$, $p_{\max}=160\,T$: `0.03170059` vs `0.01852885`) — spanning **`+4.60%` to `+71.09%`** across `solve.cpp`'s 30-point speed grid $v \in [0.032, 0.960]$ (and reaching **`+71.34%`** at $v = 0.990$, $p_{\max} = 400\,T$, $N = 192$: `0.0351765` vs `0.0205298`). Cutoff convergence at $v = 0.960$ ($N = 256, \xi \in [-6, 6]$): `+32.25%` ($12\,T$), `+49.98%` ($20\,T$), `+63.02%` ($30\,T$), `+68.39%` ($40\,T$), `+70.84%` ($60\,T$), `+71.09%` ($100\,T$: `+71.0881%`), and `+71.09%` ($160\,T$: `+71.0898%`). (The earlier `+4.12%` to `+58.75%` / `+49.18%` figures were unconverged due to the $p_{\max} = 20\,T$ cutoff and coarser discretization.)
4. **Defect 4 (Ad-hoc `0.10*v^2` drag & unphysical temperature ansatz — lines 95, 103):** Across all `4,096` `b = 1` rows, `opposition - kinetic == 0.10*v^2` to `5.00e-10`. This hard-coded quadratic drag supplies **`85.0%–85.6%`** of total opposition at $v = 0.96$, dominating `firstBalance` without solving hydrodynamic energy–momentum conservation ($\partial_\mu T^{\mu\nu} = 0$). For comparison, the exact conformal bag-model Chapman–Jouguet velocities (Espinosa et al. 2010, `arXiv:1004.4187`), $v_J(\alpha) = \frac{1 + \sqrt{3\alpha^2 + 2\alpha}}{\sqrt{3}(1+\alpha)}$, are `0.691559` ($\alpha=0.025$), `0.730140` ($0.050$), `0.756465` ($0.075$), and `0.776580` ($0.100$).
5. **Defect 5 (Degenerate `b = 0` controls & spurious non-balancing):** When `heat = 0`, `alpha` never enters `friction()`, so all `4,096` `b = 0` rows share bit-identical `kinetic` curves across `a = 0,1,2,3` (`max |k(a)-k(0)| = 0.0`) and return `firstBalance = -1` in `4,096/4,096` runs (max archived `kinetic[29] = 0.023929 < 0.025`). **Fixing Defects 1–2 alone overturns this qualitative conclusion for `case 0` ($\alpha = 0.025$):** the exact bent-trajectory RTA solver gives $\tau_{\mathrm{crit}}(v = 0.96, \alpha = 0.025) = 3.049308$, so **`332/1024` (`32.42%`)** of the archived $\tau$ realizations **do** reach kinetic force balance (e.g., at `case = 0, rep = 0`, $\tau = 3.882394$, continuous crossing speed $v^* = 0.868791$, `0.896` on the 30-point grid — a **supersonic weak detonation** since $v^* > v_J(0.025) = 0.691559$). At $\tau = 4.0$, $P_{\mathrm{bent}}(0.96) = 0.031750$ and $P_{\mathrm{bent}}(0.999) = 0.035948$ remain below $\alpha \ge 0.050$; however, in the collisionless limit $\tau \to \infty$, $P_{\mathrm{fric}}^{\mathrm{ball}}(v \to 1) = 0.122662$ exceeds all four drives.
6. **Clarification on the spatial grid (lines 80–85):** Although `z = 10*(i+0.5)/N - 5` is shadowed inside the loop by `z = tau*|vz|` and the stretched mapping `x = L*z` is undocumented (with zeroed endpoint gradients `grad[0] = grad[N-1] = 0`), setting `dx = 10*L/N` with `grad[i] = (h[i+1]^2 - h[i-1]^2)/(2*dx)` **is** mathematically self-consistent for a wall of physical width $L$: in the collisionless limit `tau = 1e6`, `L = 8` and `L = 20` agree to `<0.8%` (`0.312848` vs `0.310315` at `v = 0.48`), while in the diffusive limit `tau = 0.5`, their ratio is `0.000096 / 0.000039 = 2.46 ≈ 20/8 = 2.50`.
7. **Scope limitations vs `PC-12165`:** The single-species constant-$\tau$ model omits microscopic $2\to 2$ collision integrals, $1\to 2$ and resummed $1\to N$ transition-radiation friction ($\Delta P_{1\to 2} \sim \gamma T^3$ in `arXiv:1703.08215`; leading-log resummed $\Delta P \sim \gamma^2 T^4$ in `arXiv:2007.10343`), coupled fluid heating and self-consistent scalar wall profiles (`arXiv:2204.13120`, `arXiv:2510.27691`), and wall-radius acceleration.

---

## References

1. C. Caprini et al. (LISA Cosmology Working Group), *Detecting gravitational waves from cosmological phase transitions with LISA: an update*, *JCAP* **03** (2020) 024, `doi:10.1088/1475-7516/2020/03/024`, [`arXiv:1910.13125`](https://arxiv.org/abs/1910.13125).
2. J. van de Vis, P. Schicho, L. Niemi, B. Laurent, J. Hirvonen, and O. Gould, *WallGo investigates: Theoretical uncertainties in the bubble wall velocity*, *JHEP* **04**, 041 (2026), [`arXiv:2510.27691`](https://arxiv.org/abs/2510.27691).
3. B. Laurent and J. M. Cline, *First principles determination of bubble wall velocity*, *Phys. Rev. D* **106**, 023501 (2022), [`arXiv:2204.13120`](https://arxiv.org/abs/2204.13120).
4. S. Höche, J. Kozaczuk, A. J. Long, J. Turner, and Y. Wang, *Towards an all-orders calculation of the electroweak bubble wall velocity*, *JCAP* **03** (2021), [`arXiv:2007.10343`](https://arxiv.org/abs/2007.10343).
5. C. Branchina, S. De Curtis, L. Delle Rose, A. Notari, G. Panico, and M. Starbuck, *Thermal Masses and Bubble-Wall Friction in Cosmological Phase Transitions*, *JHEP* **12** (2026) 102, [`arXiv:2607.14867`](https://arxiv.org/abs/2607.14867).
6. T. Krajewski et al., *From friction scaling to an efficient method for estimating bubble wall velocity*, [`arXiv:2603.24583`](https://arxiv.org/abs/2603.24583) (2026).
7. G. D. Moore and T. Prokopec, *How fast can the wall move? A study of the electroweak phase transition dynamics*, *Phys. Rev. D* **52**, 7182–7204 (1995), [`arXiv:hep-ph/9506475`](https://arxiv.org/abs/hep-ph/9506475).
8. D. Bödeker and G. D. Moore, *Can electroweak bubble walls run away?*, *JCAP* **05** (2009) 009, `doi:10.1088/1475-7516/2009/05/009`, [`arXiv:0903.4099`](https://arxiv.org/abs/0903.4099).
9. D. Bödeker and G. D. Moore, *Electroweak Bubble Wall Speed Limit*, *JCAP* **05** (2017) 025, `doi:10.1088/1475-7516/2017/05/025`, [`arXiv:1703.08215`](https://arxiv.org/abs/1703.08215).
10. J. R. Espinosa, T. Konstandin, J. M. No, and G. Servant, *Energy Budget of Cosmological First-order Phase Transitions*, *JCAP* **06** (2010) 028, `doi:10.1088/1475-7516/2010/06/028`, [`arXiv:1004.4187`](https://arxiv.org/abs/1004.4187).
