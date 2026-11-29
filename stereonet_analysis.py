"""Stereonet analysis of ESS241 bedding measurements (strike/dip).

Reads the strike/dip table exported from ArcGIS Pro, cleans it, and produces:
  1. a lower-hemisphere equal-area (Schmidt) stereonet of poles to bedding,
     with Kamb-style density contours and the mean bedding plane;
  2. a rose diagram of dip directions;
  3. a histogram of dip angles;
plus a short text summary (mean orientation, Fisher statistics).

Conventions
-----------
- Strike follows the right-hand rule: the plane dips to the right of the
  strike direction, so dip direction = strike + 90.
- Coordinates: x = east, y = north, z = down. Lower hemisphere projection.

Usage
-----
    python stereonet_analysis.py Strike_Dip.xlsx
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STEEP_DIP = 25.0  # dips at or above this (degrees) are reported separately


# ============================ Data loading ===================================

def load_measurements(path: str) -> pd.DataFrame:
    """Return a table with numeric 'strike' and 'dip' columns read from the
    Excel file at path. Rows with a missing or non-numeric dip (e.g. '<Null>')
    are dropped, as are horizontal beds (dip = 0), whose strike is undefined.
    """
    raw = pd.read_excel(path)
    data = pd.DataFrame({
        'strike': pd.to_numeric(raw['Strike'], errors='coerce'),
        'dip': pd.to_numeric(raw['Dip'], errors='coerce'),
    })
    n_total = len(data)
    data = data.dropna()
    data = data[data['dip'] > 0].reset_index(drop=True)
    print(f'Read {n_total} rows; kept {len(data)} valid measurements '
          f'({n_total - len(data)} removed: missing dip or dip = 0).')
    return data


# ============================ Geometry =======================================

def pole_trend_plunge(strike: np.ndarray, dip: np.ndarray
                      ) -> tuple[np.ndarray, np.ndarray]:
    """Return (trend, plunge) in degrees of the poles to planes with the given
    right-hand-rule strike and dip.

    >>> t, p = pole_trend_plunge(np.array([0.0]), np.array([30.0]))
    >>> float(t[0]), float(p[0])
    (270.0, 60.0)
    """
    trend = (strike - 90.0) % 360.0
    plunge = 90.0 - dip
    return trend, plunge


def to_vector(trend: np.ndarray, plunge: np.ndarray) -> np.ndarray:
    """Return unit vectors (n x 3: east, north, down) for lines with the
    given trend and plunge in degrees.

    >>> np.round(to_vector(np.array([90.0]), np.array([0.0])), 6).tolist()
    [[1.0, 0.0, 0.0]]
    """
    t, p = np.radians(trend), np.radians(plunge)
    return np.column_stack([np.cos(p) * np.sin(t),
                            np.cos(p) * np.cos(t),
                            np.sin(p)])


def to_trend_plunge(vec: np.ndarray) -> tuple[float, float]:
    """Return (trend, plunge) in degrees of a single 3-vector, flipped into
    the lower hemisphere if needed.

    >>> to_trend_plunge(np.array([0.0, 0.0, 1.0]))[1]
    90.0
    """
    v = vec / np.linalg.norm(vec)
    if v[2] < 0:
        v = -v
    trend = np.degrees(np.arctan2(v[0], v[1])) % 360.0
    plunge = np.degrees(np.arcsin(np.clip(v[2], -1.0, 1.0)))
    return float(trend), float(plunge)


def project(trend: np.ndarray, plunge: np.ndarray
            ) -> tuple[np.ndarray, np.ndarray]:
    """Return (x, y) of lines projected onto a lower-hemisphere equal-area
    (Schmidt) net of radius 1. A vertical line plots at the centre and a
    horizontal line plots on the primitive circle.

    >>> x, y = project(np.array([0.0]), np.array([90.0]))
    >>> float(x[0]), float(y[0])
    (0.0, 0.0)
    """
    r = np.sqrt(2.0) * np.sin(np.radians(90.0 - plunge) / 2.0)
    t = np.radians(trend)
    return r * np.sin(t), r * np.cos(t)


def great_circle(strike: float, dip: float, n: int = 181
                 ) -> tuple[np.ndarray, np.ndarray]:
    """Return (x, y) points tracing the great circle of a plane with the given
    right-hand-rule strike and dip on the equal-area net."""
    strike_vec = to_vector(np.array([strike]), np.array([0.0]))[0]
    dip_vec = to_vector(np.array([strike + 90.0]), np.array([dip]))[0]
    angles = np.radians(np.linspace(0.0, 180.0, n))
    lines = np.outer(np.cos(angles), strike_vec) + \
        np.outer(np.sin(angles), dip_vec)
    trends, plunges = zip(*(to_trend_plunge(v) for v in lines))
    return project(np.array(trends), np.array(plunges))


# ============================ Statistics =====================================

def fisher_mean(vectors: np.ndarray) -> dict[str, float]:
    """Return the Fisher mean of unit vectors (all in the lower hemisphere):
    mean trend/plunge, resultant length R, concentration k and the 95% cone
    of confidence alpha95 (degrees)."""
    n = len(vectors)
    resultant = vectors.sum(axis=0)
    r_len = float(np.linalg.norm(resultant))
    trend, plunge = to_trend_plunge(resultant)
    k = (n - 1) / (n - r_len) if n > r_len else float('inf')
    cos_a = 1.0 - (n - r_len) / r_len * ((1.0 / 0.05) ** (1.0 / (n - 1)) - 1.0)
    alpha95 = float(np.degrees(np.arccos(np.clip(cos_a, -1.0, 1.0))))
    return {'n': n, 'trend': trend, 'plunge': plunge, 'R': r_len,
            'k': k, 'alpha95': alpha95}


def kamb_density(vectors: np.ndarray, grid_n: int = 120
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (X, Y, Z) for contouring pole density on the equal-area net.

    Z is the number of poles inside a Kamb counting cone around each grid
    node, expressed in standard deviations above the count expected for a
    uniform distribution (Kamb, 1959): cone area fraction A = 9 / (n + 9).
    """
    n = len(vectors)
    area = 9.0 / (n + 9.0)
    cos_cone = 1.0 - area          # cone half-angle from area on the sphere
    expected = n * area
    sigma = np.sqrt(n * area * (1.0 - area))

    xs = np.linspace(-1.0, 1.0, grid_n)
    X, Y = np.meshgrid(xs, xs)
    R = np.hypot(X, Y)
    inside = R <= 1.0
    # invert the equal-area projection back to a lower-hemisphere vector
    theta = 2.0 * np.arcsin(np.clip(R / np.sqrt(2.0), 0.0, 1.0))
    trend = np.arctan2(X, Y)
    nodes = np.stack([np.sin(theta) * np.sin(trend),
                      np.sin(theta) * np.cos(trend),
                      np.cos(theta)], axis=-1)
    # axial data: use |cos| so antipodal directions count the same
    cosines = np.abs(nodes.reshape(-1, 3) @ vectors.T)
    counts = (cosines >= cos_cone).sum(axis=1).reshape(X.shape)
    Z = (counts - expected) / sigma
    Z[~inside] = np.nan
    return X, Y, Z


# ============================ Plotting =======================================

def draw_net(ax: plt.Axes) -> None:
    """Draw the primitive circle and N/E/S/W ticks on ax."""
    circle = np.linspace(0, 2 * np.pi, 361)
    ax.plot(np.cos(circle), np.sin(circle), 'k-', lw=1)
    for ang, lab in [(0, 'N'), (90, 'E'), (180, 'S'), (270, 'W')]:
        a = np.radians(ang)
        ax.plot([0.97 * np.sin(a), np.sin(a)], [0.97 * np.cos(a), np.cos(a)],
                'k-', lw=1)
        ax.text(1.09 * np.sin(a), 1.09 * np.cos(a), lab,
                ha='center', va='center', fontsize=10)
    ax.plot(0, 0, 'k+', ms=6)
    ax.set_xlim(-1.18, 1.18)
    ax.set_ylim(-1.18, 1.18)
    ax.set_aspect('equal')
    ax.axis('off')


def plot_all(data: pd.DataFrame, out_png: str) -> dict[str, float]:
    """Create the three-panel figure, save it to out_png and return the
    Fisher statistics of the gently dipping beds."""
    trend, plunge = pole_trend_plunge(data['strike'].to_numpy(),
                                      data['dip'].to_numpy())
    vectors = to_vector(trend, plunge)
    gentle = data['dip'].to_numpy() < STEEP_DIP

    stats_gentle = fisher_mean(vectors[gentle])
    mean_strike = (stats_gentle['trend'] + 90.0) % 360.0
    mean_dip = 90.0 - stats_gentle['plunge']

    fig = plt.figure(figsize=(13, 4.6))
    ax1 = fig.add_subplot(1, 3, 1)
    ax2 = fig.add_subplot(1, 3, 2, projection='polar')
    ax3 = fig.add_subplot(1, 3, 3)

    # 1. stereonet
    X, Y, Z = kamb_density(vectors)
    levels = np.arange(2, np.nanmax(Z) + 2, 2)
    if len(levels) > 1:
        cf = ax1.contourf(X, Y, Z, levels=levels, cmap='Blues', alpha=0.8)
        fig.colorbar(cf, ax=ax1, shrink=0.7, label='Kamb density (σ)')
    px, py = project(trend, plunge)
    ax1.plot(px[gentle], py[gentle], 'o', ms=3.5, mfc='white', mec='k',
             label=f'poles, dip < {STEEP_DIP:.0f}° (n={gentle.sum()})')
    ax1.plot(px[~gentle], py[~gentle], '^', ms=4.5, mfc='orange', mec='k',
             label=f'poles, dip ≥ {STEEP_DIP:.0f}° (n={(~gentle).sum()})')
    gx, gy = great_circle(mean_strike, mean_dip)
    ax1.plot(gx, gy, 'r-', lw=1.6,
             label=f'mean bedding {mean_strike:03.0f}/{mean_dip:.0f}')
    draw_net(ax1)
    ax1.set_title('Poles to bedding (lower hemisphere, equal area)',
                  fontsize=10)
    ax1.legend(loc='upper center', bbox_to_anchor=(0.5, -0.02), fontsize=8,
               frameon=False)

    # 2. rose diagram of dip directions
    dip_dir = np.radians((data['strike'].to_numpy() + 90.0) % 360.0)
    bins = np.radians(np.arange(0, 361, 10))
    counts, _ = np.histogram(dip_dir, bins=bins)
    ax2.bar(bins[:-1], counts, width=np.radians(10), align='edge',
            color='steelblue', edgecolor='k', lw=0.5)
    ax2.set_theta_zero_location('N')
    ax2.set_theta_direction(-1)
    ax2.set_title('Dip directions (10° bins)', fontsize=10, pad=14)

    # 3. dip histogram
    ax3.hist(data['dip'], bins=np.arange(0, 91, 5), color='grey',
             edgecolor='k')
    ax3.axvline(STEEP_DIP, color='orange', ls='--', lw=1)
    ax3.set_xlabel('Dip (°)')
    ax3.set_ylabel('Number of measurements')
    ax3.set_title('Dip angles', fontsize=10)

    fig.tight_layout()
    fig.savefig(out_png, dpi=200, bbox_inches='tight')
    stats_gentle['mean_strike'] = mean_strike
    stats_gentle['mean_dip'] = mean_dip
    return stats_gentle


def main(path: str) -> None:
    """Run the full analysis on the Excel file at path."""
    data = load_measurements(path)
    stats = plot_all(data, 'stereonet_ESS241.png')
    steep = data[data['dip'] >= STEEP_DIP]
    print(f"\nGently dipping beds (dip < {STEEP_DIP:.0f}°), n = {stats['n']}:")
    print(f"  mean bedding (RHR)     {stats['mean_strike']:05.1f} / "
          f"{stats['mean_dip']:.1f}")
    print(f"  mean pole trend/plunge {stats['trend']:05.1f} / "
          f"{stats['plunge']:.1f}")
    print(f"  Fisher k = {stats['k']:.1f}, alpha95 = {stats['alpha95']:.1f}°")
    print(f"\nSteeper beds (dip ≥ {STEEP_DIP:.0f}°): n = {len(steep)}, "
          f"dip range {steep['dip'].min():.0f}–{steep['dip'].max():.0f}°")
    print('\nFigure saved to stereonet_ESS241.png')


if __name__ == '__main__':
    import doctest
    doctest.testmod()
    main(sys.argv[1] if len(sys.argv) > 1 else 'Strike_Dip.xlsx')
