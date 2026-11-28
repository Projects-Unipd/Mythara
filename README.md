# Mythara Exoplanetary Tour — Gravity-Assist Trajectory Optimization

## Overview

This repository contains our solution and trajectory optimization code for the **Mythara** exoplanetary system tour mission (Group Project 2026). An unmanned, propellant-less explorer arrives from interstellar space and must achieve capture and maximize scientific return through gravity assists within a strict **300-year** mission window from reference epoch $t = 0$.

Because no propellant is available for capture or maneuvering, trajectory design relies on careful choreography of planetary flybys, perihelion passages, and multi-body resonances across the Mythara system.

---

## The Mythara System & Scientific Weights

At the center of the system is **Mythara**, a G1V main-sequence star ($\sim 1.05\,M_\odot$) whose equatorial plane defines the system ecliptic. Scientific return is weighted across seven planets and the enigmatic dwarf planet **Nyxar**.

| Body ID | Body Name | Scientific Weight ($w_k$) | System Role & Notes |
| :---: | :--- | :---: | :--- |
| `4` | **Cindrel** | `3` | Venus-sized, inclined terrestrial planet interior to the main asteroid belt |
| `1000` | **Nyxar** | `5` | Dwarf planet in the main asteroid belt; modeled as massless, possible alien megastructure |
| `5` | **Aurelios** | `7` | Ringed Saturn-mass gas giant shaping the main asteroid belt via resonances |
| `6` | **Tharos** | `10` | Super-Jovian gas giant; largest native planet, strong gravity-assist tool and hazard |
| `7` | **Glacior** | `15` | Ice giant (Uranus/Neptune scale) with volatile-rich atmosphere and extreme seasons |
| `8` | **Ashkara** | `20` | Stripped ice giant core (dense super-Earth) with exposed mantle |
| `9` | **Varuun** | `35` | Captured Jovian exoplanet on a retrograde orbit in a 2:1 resonance |
| `10` | **Xerion** | `50` | Highly eccentric, highly inclined giant planet in a 1:2 resonance with Varuun |

---

## Objective Function & Scoring

The mission objective is to **maximize** the scientific return score $J$:

$$J = b \sum_{k \in \text{ID}} w_k \sum_{i=1}^{N_k} \left[ S(\hat{r}_{k,i}) \times F(V_{\infty,k,i}) \right]$$

Where:
* **$b$ (Grand Tour Bonus):** $b = 1.2$ if the solution includes scientific flybys of **all seven planets and Nyxar**; otherwise $b = 1.0$.
* **$N_k$ (Scientific Flyby Cap):** Up to $N_k \le 13$ flybys per body (in chronological order) may be flagged as scientific and contribute to $J$; non-scientific flybys are allowed for navigation/trajectory shaping.
* **$\hat{r}_{k,i}$:** Unit heliocentric position vector of body $k$ at its $i$-th scientific flyby.
* **$V_{\infty,k,i}$:** Hyperbolic excess velocity magnitude (in $\text{km/s}$) of the spacecraft relative to body $k$ at its $i$-th scientific flyby.

### Seasonal Diversity Term $S(\hat{r}_{k,i})$

Rewards observing a body across varied heliocentric viewing geometries rather than repeating similar solar phase angles:

$$S(\hat{r}_{k,1}) = 1$$

$$S(\hat{r}_{k,i}) = 0.1 + \frac{0.9}{1 + 10 \sum_{j=1}^{i-1} \exp\!\left(-\frac{\left[\arccos_{\text{deg}}(\hat{r}_{k,j} \cdot \hat{r}_{k,i})\right]^2}{50}\right)}$$

*(Note: $\arccos_{\text{deg}}$ denotes the arccosine function returning angles in degrees in $[0^\circ, 180^\circ]$.)*

### Flyby Velocity Penalty Term $F(V_\infty)$

Balances observation dwell time (penalizing high $V_\infty$) against radiation/environmental risk and close-encounter uncertainty (penalizing very low, rendezvous-like $V_\infty$), with $V_\infty$ in $\text{km/s}$:

$$F(V_\infty) = 0.2 + \frac{\exp(-V_\infty / 13)}{1 + \exp[-5(V_\infty - 1.5)]}$$

### Tie-Breaking Rules

If two solutions match to **three decimal places** in $J$:
1. Greater total number of scientific flybys wins.
2. If still tied, larger initial incoming velocity wins.

---

## Coordinate Frame & Initial Conditions

* **Origin & Axes:** Centered at Mythara.
  * $+\hat{x}$: Parallel to the ecliptic plane (accretion disk orbital plane), pointing from the initial entry plane toward Mythara.
  * $+\hat{z}$: Perpendicular to the ecliptic plane, aligned with the accretion disk's orbital angular momentum vector.
  * $+\hat{y}$: Defined via right-handed triad $\hat{y} = \hat{z} \times \hat{x}$.
* **Epoch & Ephemerides:** Orbital elements in ephemeris files use Mean Anomaly referenced to $t = 0$.
* **Initial Condition Plane:** Defined at initial time $t = t_0$ with $0 \le t_0 \le 300\text{ years}$:
  * $X = -200\text{ AU}$
  * $Y$: Free
  * $Z$: Free
  * $V_x$: Free (positive $V_x$ recommended)
  * $V_y = 0$, $V_z = 0$

---

## Physical Constants & Flyby Assumptions

### Constants

| Constant | Value |
| :--- | :--- |
| **1 AU** | `149597870.691 km` |
| **Mythara $\mu$ ($GM$)** | `139348062043.343 km³/s²` |
| **1 Day** | `86400 s` |
| **1 Year** | `365.25 days` |

### Zero-Time / Patched-Conics Flyby Model

Flybys are treated as instantaneous ("zero-time") events in heliocentric time ($t_{\text{IN}} = t_{\text{OUT}}$) at the body's position ($\vec{r}_{\text{IN}} = \vec{r}_{\text{OUT}} = \vec{r}_P$).

**Planetary Flybys (IDs `4`–`10`):** Modeled via patched conics with equal hyperbolic excess speed ($\vert{}\vec{V}_{\infty,\text{IN}}\vert{} = \vert{}\vec{V}_{\infty,\text{OUT}}\vert{} = V_\infty$) and inertial velocities:

$$\vec{V}_{\text{IN}} = \vec{V}_P + \vec{V}_{\infty,\text{IN}}, \qquad \vec{V}_{\text{OUT}} = \vec{V}_P + \vec{V}_{\infty,\text{OUT}}$$

The hyperbolic turn angle $\delta$ satisfies:

$$\sin\!\left(\frac{\delta}{2}\right) = \frac{1}{e} = \frac{1}{1 + \dfrac{V_\infty^2 (R_{\text{PL}} + h)}{\mu_P}}, \qquad \vec{V}_{\infty,\text{IN}} \cdot \vec{V}_{\infty,\text{OUT}} = V_\infty^2 \cos\delta$$

where $h$ is pericenter altitude, $R_{\text{PL}}$ is planetary radius, and $\mu_P$ is the planet's gravitational parameter.

**Nyxar Flybys (ID `1000`):** Treated as massless, so $\vec{V}_{\infty,\text{OUT}} = \vec{V}_{\infty,\text{IN}}$ (continuous velocity vector across the encounter).

---

## Constraints & Verification Tolerances

### Mission Constraints

1. **Time Window:** All events (start time $t_0$, flybys, and final time) must lie within $0 \le t \le 300\text{ years}$ from $t = 0$.
2. **Perihelion Limit:** All close approaches to Mythara must be $\ge 0.05\text{ AU}$, except **at most one** thermal-protected perihelion passage down to $0.01\text{ AU}$ (at any point in the tour).
3. **Repeat Flyby Separation:** Consecutive flybys (scientific or non-scientific) of the **same body** must be separated in time by at least **$\frac{1}{3}$ of that body's orbital period** around Mythara.
4. **Encounter Matching:** Spacecraft heliocentric position at a flyby must match the target body's position at that time (within conic position tolerance).
5. **Flyby Altitude Bounds:** Planetary flyby pericenter altitudes must satisfy $0.1\,R_{\text{PL}} \le h \le 100\,R_{\text{PL}}$.
6. **Massless Nyxar:** $\vec{V}_\infty$ is continuous in both magnitude and direction at Nyxar.

### Verification Tolerances

| Parameter | Tolerance / Requirement |
| :--- | :--- |
| **Conic Position & Velocity** | `100 m` ; `0.1 mm/s` |
| **Initial (Start) Position & Velocity** | `100 m` ; `0.1 mm/s` |
| **$V_\infty$ Equality** | `0.1 mm/s` |
| **Time, Position & Velocity Continuity** | To all reported digits of accuracy |
| **Numerical Integration Relative Tolerance** | `1e-4` (position & velocity over 1 propagated segment) |
| **Integration Reporting Interval** | `> 60 s` (typically much longer) |
| **Flyby-Altitude Tolerance** | `100 m` |
| **Perihelion-Altitude Tolerance** | `1 km` |

---

## Repository Structure

<!-- Update this section once you upload your code and data files -->

```text
.
├── README.md
├── ephemerides/          # Body orbital element files (t = 0 epoch)
├── src/                  # Trajectory propagation, patched conics & optimizer
├── solutions/            # Generated tour submission files
└── tests/                # Constraint & tolerance validation scripts
