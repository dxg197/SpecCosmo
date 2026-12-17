"""Physical-scale presets for the Biermann (frw_linear) setup.

The reference is the CMB-scale box of examples/par/Biermann_VIZ_*_GRc.par (half-width 1.8e11
code units = 29 Gpc at 6.2 code units per pc, so about 58 Gpc across), calibrated so that the rms temperature perturbation is
dT/T = 4.0e-5 at the radiation-to-matter transition (Barrera et al. 2023, sec. 6), with the
scalar, EW and QCD contributions balanced, on the Planck 2018 background.

A smaller box keeps the same mode numbers, so every wavenumber is R = L_ref / L times higher.
  * Scalar amplitudes follow the Planck 2018 primordial tilt: amplitude ~ k^((n_s - 1)/2),
    so they are multiplied by f = R^((n_s - 1)/2).
  * Tensors are kept flat (n_t ~ 0, the inflationary prediction): the code's tensor amplitude
    is rho_pert * ts_ratio, so ts_ratio is divided by f.
  * A seed magnetic field (maxbb) follows the causal spectrum of a field made by a phase
    transition or the Biermann battery: on scales far above the correlation length (the horizon
    when it formed) P_B ~ k^n_B with n_B = 2, so the field on scale L goes as L^-(n_B+3)/2 and
    maxbb is multiplied by R^((n_B + 3)/2) = R^2.5. maxbb is the value the user set, carried from
    the box it was set for (0, the default, stays 0).
  * The EW and QCD velocities and the background are the same at every scale.
There is no direct dT measurement below about 10 Mpc; the smaller scales are extrapolations.
"""

REF_HALF_WIDTH = 1.8e11      # code units, the CMB box
REF_AMPLITUDE = 5.116712e-13 # rho_pert = rho_dark_pert = temp_pert (rms) at the CMB box
                             # (1.88e-12 before the Dec 2026 rms normalisation, x0.2721655)
REF_TS_RATIO = 0.1897  # sqrt(r), r = 0.036 Planck/BICEP-Keck upper limit (was 1.272792)
N_S = 0.9649                 # Planck 2018 scalar spectral index
N_B = 2.0                    # causal magnetic spectral index (P_B ~ k^n_B above the correlation length)
CODE_UNITS_PER_PC = 6.2      # convention of the example files (the "_PC" box has half-width 6.2)

FIXED = [  # (thorn, parameter, value): the same at every scale
    ("MHD_INIT", "irho", "6.43228e18"),
    ("MHD_INIT", "irho_dark", "3.46860e19"),
    ("MHD_INIT", "cosmo_constant", "9.78738e-36"),
    ("MHD_INIT", "maxvel_EW", "4.338100e-3"),
    ("MHD_INIT", "maxvel_QCD", "4.290370e-6"),
    ("MHD_INIT", "velocity_freq_max", "8"),
]

PRESETS = [  # (label, half-width in code units)
    ("CMB (half-width 29 Gpc, calibrated)", REF_HALF_WIDTH),
    ("Mpc", 6.2e6),
    ("kpc", 6.2e3),
    ("pc", 6.2),
]
CUSTOM = "Custom box size…"

UNITS = {"code units": 1.0, "pc": CODE_UNITS_PER_PC, "kpc": 1e3 * CODE_UNITS_PER_PC,
         "Mpc": 1e6 * CODE_UNITS_PER_PC, "Gpc": 1e9 * CODE_UNITS_PER_PC}


def tilt_factor(half_width, n_s=N_S):
    """Scalar amplitude factor relative to the CMB box."""
    return (REF_HALF_WIDTH / float(half_width)) ** ((n_s - 1.0) / 2.0)


def bfield_factor(half_width, n_b=N_B):
    """Seed-field (maxbb) factor relative to the CMB box: R^((n_B + 3)/2)."""
    return (REF_HALF_WIDTH / float(half_width)) ** ((n_b + 3.0) / 2.0)


def maxbb_for(half_width, maxbb, from_half_width, n_b=N_B):
    """maxbb for a box of half_width, given the value maxbb set for a box of from_half_width."""
    return float(maxbb) * bfield_factor(half_width, n_b) / bfield_factor(from_half_width, n_b)


def _fmt(x):
    return "%.4g" % x


def parameters(half_width, n_s=N_S, maxbb=None, maxbb_half_width=None):
    """[(thorn, name, value)] to set for a box of the given half-width (code units). maxbb, if
    given, is the seed field set for a box of maxbb_half_width; it is rescaled causally."""
    if not half_width > 0:
        raise ValueError("the box half-width must be positive")
    f = tilt_factor(half_width, n_s)
    amp = "%.7g" % (REF_AMPLITUDE * f)  # 7 digits: GW diagnostics react to 1e-5 changes
    out = []
    for axis in "xyz":
        out.append(("CartGrid3D", axis + "min", _fmt(-half_width)))
        out.append(("CartGrid3D", axis + "max", _fmt(half_width)))
    out += [("MHD_INIT", n, amp) for n in ("rho_pert", "rho_dark_pert", "temp_pert")]
    out.append(("MHD_INIT", "ts_ratio", "%.7g" % (REF_TS_RATIO / f)))
    if maxbb is not None and maxbb_half_width and maxbb_half_width > 0:
        out.append(("MHD_INIT", "maxbb", "%.6g" % maxbb_for(half_width, maxbb, maxbb_half_width)))  # 6 digits: no drift when switching back and forth
    out += FIXED
    return out


def preset_for(half_width, tol=0.01):
    """The preset label whose box matches half_width, or None."""
    try:
        h = abs(float(half_width))
    except (TypeError, ValueError):
        return None
    for label, w in PRESETS:
        if abs(h - w) <= tol * w:
            return label
    return None


def describe(half_width):
    """Short text: the box in pc-based units and the scaling factors."""
    h = float(half_width)
    pc = h / CODE_UNITS_PER_PC
    for unit, s in (("Gpc", 1e9), ("Mpc", 1e6), ("kpc", 1e3), ("pc", 1.0)):
        if pc >= s or unit == "pc":
            size = "%.3g %s" % (pc / s, unit)
            break
    f = tilt_factor(h)
    return "box ±%s code units (≈ %s); scalar amplitude ×%.4f, ts_ratio %.4g, seed B ×%.3g vs CMB" % (
        _fmt(h), size, f, REF_TS_RATIO / f, bfield_factor(h))
