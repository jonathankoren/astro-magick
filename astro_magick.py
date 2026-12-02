#!/usr/bin/env python3
"""
✦ ASTRO MAGICK ✦
Command-line astronomical almanac for magickal practice.
Powered by Skyfield + JPL ephemeris DE421 for high-accuracy positions.

On first run, skyfield will download de421.bsp (~17MB) to the current directory.

Usage:
    python3 astro_magick.py
    python3 astro_magick.py --date 2026-03-21
    python3 astro_magick.py --lat 51.5074 --lon -0.1278 --timezone Europe/London
    python3 astro_magick.py --days 7
"""

import argparse
import configparser
import datetime
import json
import math
import pathlib
import sys
from zoneinfo import ZoneInfo

try:
    from skyfield import almanac
    from skyfield.api import load, wgs84, N, E, Star, load_constellation_map, position_of_radec
    from skyfield.framelib import ecliptic_frame
    from skyfield.eclipselib import lunar_eclipses
    from skyfield.data import hipparcos
except ImportError:
    print("ERROR: skyfield is not installed.", file=sys.stderr)
    print("Install it with:  pip install skyfield")
    sys.exit(1)

# ─────────────────────────────────────────────
#  CONSTANTS
# ─────────────────────────────────────────────

ZODIAC = [
    ("Aries",        0,  30), ("Taurus",      30,  60), ("Gemini",      60,  90),
    ("Cancer",      90, 120), ("Leo",        120, 150), ("Virgo",      150, 180),
    ("Libra",      180, 210), ("Scorpio",    210, 240), ("Sagittarius",240, 270),
    ("Capricorn",  270, 300), ("Aquarius",   300, 330), ("Pisces",     330, 360),
]

ZODIAC_SYMBOLS = {
    "Aries": "♈", "Taurus": "♉", "Gemini": "♊", "Cancer": "♋",
    "Leo": "♌", "Virgo": "♍", "Libra": "♎", "Scorpio": "♏",
    "Sagittarius": "♐", "Capricorn": "♑", "Aquarius": "♒", "Pisces": "♓",
}

PLANET_SYMBOLS = {
    "Sun": "☉", "Moon": "☽", "Mercury": "☿", "Venus": "♀",
    "Mars": "♂", "Jupiter": "♃", "Saturn": "♄",
}

SKYFIELD_NAMES = {
    "Sun":     "sun",
    "Moon":    "moon",
    "Mercury": "mercury",
    "Venus":   "venus",
    "Mars":    "mars",
    "Jupiter": "jupiter barycenter",
    "Saturn":  "saturn barycenter",
}

# ─────────────────────────────────────────────
#  BEHENIAN FIXED STARS
# ─────────────────────────────────────────────
#
# The 15 Behenian fixed stars, identified by Hipparcos catalog number.
# Positions are computed at runtime via Skyfield from the HIP catalog,
# so they are always accurate to the current epoch (no hand-coded values).
#
# HIP numbers:
#   Algol=14576  Alcyone=17702  Aldebaran=21421  Capella=24608
#   Sirius=32349 Procyon=37279  Regulus=49669    Alkaid=67301
#   Algorab=59803 Spica=65474  Arcturus=69673   Alphecca=76267
#   Antares=80763 Vega=91262   Deneb Algedi=107556

BEHENIAN_HIP = [
    ("Algol",         14576),   # Beta Persei
    ("Alcyone",       17702),   # Eta Tauri (Pleiades)
    ("Aldebaran",     21421),   # Alpha Tauri
    ("Capella",       24608),   # Alpha Aurigae
    ("Sirius",        32349),   # Alpha Canis Majoris
    ("Procyon",       37279),   # Alpha Canis Minoris
    ("Regulus",       49669),   # Alpha Leonis
    ("Alkaid",        67301),   # Eta Ursae Majoris
    ("Algorab",       59803),   # Delta Corvi
    ("Spica",         65474),   # Alpha Virginis
    ("Arcturus",      69673),   # Alpha Bootis
    ("Alphecca",      76267),   # Alpha Coronae Borealis
    ("Antares",       80763),   # Alpha Scorpii
    ("Vega",          91262),   # Alpha Lyrae
    ("Deneb Algedi", 107556),   # Delta Capricorni
    ("Fomalhaut",    113368),   # Alpha Piscis Austrini
]

BEHENIAN_ORB  = 6.0   # degrees — traditional influence orb
BEHENIAN_WARN = 20.0  # degrees — show approach countdown within this

# Module-level cache: populated on first call to get_behenian_stars()
_BEHENIAN_STAR_CACHE = None   # list of (name, Star object)
_HIP_DF_CACHE        = None   # hipparcos dataframe


def get_behenian_stars():
    """
    Load the Hipparcos catalog (downloads on first run, ~37MB) and return
    a list of (name, skyfield.Star) for each of the 15 Behenian stars.
    Results are cached so the catalog is only parsed once per run.
    """
    global _BEHENIAN_STAR_CACHE, _HIP_DF_CACHE
    if _BEHENIAN_STAR_CACHE is not None:
        return _BEHENIAN_STAR_CACHE

    if _HIP_DF_CACHE is None:
        print("Loading Hipparcos catalog (downloads hip_main.dat on first run, ~37MB)...",
              file=sys.stderr)
        with load.open(hipparcos.URL) as f:
            _HIP_DF_CACHE = hipparcos.load_dataframe(f)

    _BEHENIAN_STAR_CACHE = [
        (name, Star.from_dataframe(_HIP_DF_CACHE.loc[hip_id]))
        for name, hip_id in BEHENIAN_HIP
    ]
    return _BEHENIAN_STAR_CACHE


def behenian_ecl_lon(star_obj, earth, ts, t):
    """Return the ecliptic longitude of a Star object at time t."""
    astr = earth.at(t).observe(star_obj).apparent()
    _, lon, _ = astr.frame_latlon(ecliptic_frame)
    return lon.degrees % 360.0


def star_alt_at(star_obj, observer, ts, t_tt):
    """Return altitude in degrees of star at given TT JD."""
    t = ts.tt_jd(t_tt)
    alt, _, _ = observer.at(t).observe(star_obj).apparent().altaz()
    return alt.degrees


def ecl_separation(lon_a, lon_b):
    """Shortest angular distance between two ecliptic longitudes (0–180°)."""
    diff = abs(lon_a - lon_b) % 360.0
    return diff if diff <= 180.0 else 360.0 - diff


# Module-level cache for the IAU constellation lookup function
_CONSTELLATION_AT = None

# Full IAU constellation abbreviation → proper name
IAU_CONST_NAMES = {
    "And": "Andromeda",    "Ant": "Antlia",       "Aps": "Apus",
    "Aqr": "Aquarius",     "Aql": "Aquila",        "Ara": "Ara",
    "Ari": "Aries",        "Aur": "Auriga",        "Boo": "Boötes",
    "Cae": "Caelum",       "Cam": "Camelopardalis","Cnc": "Cancer",
    "CVn": "Canes Venatici","CMa": "Canis Major",  "CMi": "Canis Minor",
    "Cap": "Capricornus",  "Car": "Carina",        "Cas": "Cassiopeia",
    "Cen": "Centaurus",    "Cep": "Cepheus",       "Cet": "Cetus",
    "Cha": "Chamaeleon",   "Cir": "Circinus",      "Col": "Columba",
    "Com": "Coma Berenices","CrA": "Corona Australis","CrB": "Corona Borealis",
    "Crv": "Corvus",       "Crt": "Crater",        "Cru": "Crux",
    "Cyg": "Cygnus",       "Del": "Delphinus",     "Dor": "Dorado",
    "Dra": "Draco",        "Equ": "Equuleus",      "Eri": "Eridanus",
    "For": "Fornax",       "Gem": "Gemini",        "Gru": "Grus",
    "Her": "Hercules",     "Hor": "Horologium",    "Hya": "Hydra",
    "Hyi": "Hydrus",       "Ind": "Indus",         "Lac": "Lacerta",
    "Leo": "Leo",          "LMi": "Leo Minor",     "Lep": "Lepus",
    "Lib": "Libra",        "Lup": "Lupus",         "Lyn": "Lynx",
    "Lyr": "Lyra",         "Men": "Mensa",         "Mic": "Microscopium",
    "Mon": "Monoceros",    "Mus": "Musca",         "Nor": "Norma",
    "Oct": "Octans",       "Oph": "Ophiuchus",     "Ori": "Orion",
    "Pav": "Pavo",         "Peg": "Pegasus",       "Per": "Perseus",
    "Phe": "Phoenix",      "Pic": "Pictor",        "Psc": "Pisces",
    "PsA": "Piscis Austrinus","Pup": "Puppis",     "Pyx": "Pyxis",
    "Ret": "Reticulum",    "Sge": "Sagitta",       "Sgr": "Sagittarius",
    "Sco": "Scorpius",     "Scl": "Sculptor",      "Sct": "Scutum",
    "Ser": "Serpens",      "Sex": "Sextans",       "Tau": "Taurus",
    "Tel": "Telescopium",  "Tri": "Triangulum",    "TrA": "Triangulum Australe",
    "Tuc": "Tucana",       "UMa": "Ursa Major",    "UMi": "Ursa Minor",
    "Vel": "Vela",         "Vir": "Virgo",         "Vol": "Volans",
    "Vul": "Vulpecula",
}


def star_true_constellation(star_obj, earth, ts, t):
    """
    Return the true IAU constellation name for a star using Skyfield's
    load_constellation_map(), which uses the official 2D boundary data
    (RA + Dec, not just ecliptic longitude).  Returns full name e.g. 'Canis Major'.
    """
    global _CONSTELLATION_AT
    if _CONSTELLATION_AT is None:
        _CONSTELLATION_AT = load_constellation_map()
    astr = earth.at(t).observe(star_obj).apparent()
    ra, dec, _ = astr.radec()
    pos  = position_of_radec(ra.hours, dec.degrees)
    abbr = _CONSTELLATION_AT(pos)
    return IAU_CONST_NAMES.get(abbr, abbr)


def find_conjunction_time(planet_name, star_name, start_date, eph, ts, observer,
                           topos, tz, max_days=366):
    """
    Find the time of closest approach between planet_name and star_name within
    max_days of start_date.

    Strategy: sample ecliptic separation at 6-hour intervals across the full
    window to find the global minimum.  Then ternary-refine to minute accuracy.

    Returns the local datetime of closest approach if the planet is actually
    approaching (minimum separation < current separation), else None.
    Returning None means the planet is moving away — the caller should drop
    the row.
    """
    stars    = get_behenian_stars()
    star_obj = next((s for n, s in stars if n == star_name), None)
    if star_obj is None:
        return None

    earth      = eph["earth"]
    planet_obj = eph[SKYFIELD_NAMES[planet_name]]

    t0 = ts.from_datetime(
        datetime.datetime(start_date.year, start_date.month, start_date.day,
                          0, 0, 0, tzinfo=datetime.timezone.utc))
    t1 = ts.tt_jd(t0.tt + max_days)

    def sep_at(tt):
        t  = ts.tt_jd(tt)
        p  = earth.at(t).observe(planet_obj).apparent()
        s  = earth.at(t).observe(star_obj).apparent()
        _, pl, _ = p.frame_latlon(ecliptic_frame)
        _, sl, _ = s.frame_latlon(ecliptic_frame)
        pv = pl.degrees % 360.0
        sv = sl.degrees % 360.0
        d  = abs(pv - sv) % 360.0
        return d if d <= 180.0 else 360.0 - d

    # Current separation (at start_date noon)
    current_sep = sep_at(t0.tt + 0.5)  # noon on start_date

    # Sample every 6 hours to find the global minimum
    n_steps   = int(max_days * 4)  # 4 samples/day
    step      = (t1.tt - t0.tt) / n_steps
    best_sep  = current_sep
    best_tt   = t0.tt

    for i in range(n_steps + 1):
        tt  = t0.tt + i * step
        sep = sep_at(tt)
        if sep < best_sep:
            best_sep = sep
            best_tt  = tt

    # If the minimum is not better than current, planet is moving away
    if best_sep >= current_sep - 0.01:   # 0.01° tolerance for floating point
        return None

    # Ternary-refine around the best sample (±2 days) to minute accuracy
    lo = max(t0.tt, best_tt - 2.0)
    hi = min(t1.tt, best_tt + 2.0)
    for _ in range(60):
        span = hi - lo
        if span < 1e-5:          # ~1 second precision
            break
        m1 = lo + span / 3
        m2 = hi - span / 3
        if sep_at(m1) < sep_at(m2):
            hi = m2
        else:
            lo = m1

    t_min = ts.tt_jd((lo + hi) / 2)
    return t_min.utc_datetime().astimezone(tz)


def behenian_aspects(planet_name, ecl_lon, retrograde, date, tz, eph, ts, observer, topos):
    """
    Return list of dicts for each Behenian star within BEHENIAN_WARN degrees.
    Each dict: {star, separation, within_orb, approach_dt}
    approach_dt is a local datetime computed via Skyfield, or None if within orb.
    """
    earth = eph["earth"]
    t_noon = ts.from_datetime(
        datetime.datetime(date.year, date.month, date.day, 12, 0, 0,
                          tzinfo=datetime.timezone.utc))

    stars   = get_behenian_stars()
    results = []
    for star_name, star_obj in stars:
        star_lon = behenian_ecl_lon(star_obj, earth, ts, t_noon)
        sep      = ecl_separation(ecl_lon, star_lon)
        if sep > BEHENIAN_WARN:
            continue

        within_orb  = sep <= BEHENIAN_ORB
        approach_dt = None
        if not within_orb:
            approach_dt = find_conjunction_time(
                planet_name, star_name, date, eph, ts, observer, topos, tz)

        results.append({
            "star":        star_name,
            "separation":  round(sep, 2),
            "within_orb":  within_orb,
            "approach_dt": approach_dt,
        })

    results.sort(key=lambda r: r["separation"])
    return results


def zodiac_sign(lon_deg):
    lon = lon_deg % 360.0
    for name, start, end in ZODIAC:
        if start <= lon < end:
            return name
    raise ValueError(
        f"Could not determine zodiac sign for ecliptic longitude "
        f"{lon_deg:.6f}° (normalized: {lon:.6f}°)"
    )

def fmt_time(dt_utc, tz):
    if dt_utc is None:
        return "---"
    return dt_utc.astimezone(tz).strftime("%H:%M")


# ─────────────────────────────────────────────
#  ASTRONOMICAL CONSTELLATION  (IAU boundaries)
# ─────────────────────────────────────────────
#
# Ecliptic longitude boundaries from David Asher / Human Orrery project,
# calculated where the J2000 ecliptic crosses IAU B1875 constellation borders.
# Source: https://www.cantab.net/users/davidasher/orrery/zodiac.html
#
# Note: Ophiuchus appears between Scorpius and Sagittarius (241.047–266.238°).
# The ecliptic crosses 13 constellations, not 12.
#
# Boundary = ecliptic longitude where the named constellation BEGINS.
# Constellations are listed in order; the last entry wraps at 360°.

# (boundary_start_deg, constellation_name)
IAU_ECL_BOUNDARIES = [
    (  0.000, "Pisces"),
    ( 28.687, "Aries"),
    ( 53.417, "Taurus"),
    ( 90.140, "Gemini"),
    (117.988, "Cancer"),
    (138.038, "Leo"),
    (173.851, "Virgo"),
    (217.810, "Libra"),
    (241.047, "Scorpius"),
    (247.638, "Ophiuchus"),
    (266.238, "Sagittarius"),
    (299.656, "Capricornus"),
    (327.488, "Aquarius"),
    (351.650, "Pisces"),      # Pisces resumes after Aquarius
]

def astronomical_constellation(ecl_lon_deg):
    """
    Return (constellation_name, pct_through) for the given J2000 ecliptic longitude.
    pct_through is 0 at the constellation start boundary, 100 at its end (int).
    """
    lon = ecl_lon_deg % 360.0
    for i, (start, name) in enumerate(IAU_ECL_BOUNDARIES):
        end = IAU_ECL_BOUNDARIES[i + 1][0] if i + 1 < len(IAU_ECL_BOUNDARIES) else 360.0
        if start <= lon < end:
            pct = int((lon - start) / (end - start) * 100)
            return name, pct
    return "Pisces", 0


def fmt_ra(ra_deg):
    """Format right ascension as HHh MMm SSs."""
    total_sec = ra_deg / 15.0 * 3600.0
    h = int(total_sec // 3600)
    m = int((total_sec % 3600) // 60)
    s = total_sec % 60
    return f"{h:02d}h {m:02d}m {s:04.1f}s"


def fmt_dec(dec_deg):
    """Format declination as +DD° MM' SS\"."""
    sign = "+" if dec_deg >= 0 else "-"
    d = abs(dec_deg)
    deg = int(d)
    m   = int((d - deg) * 60)
    s   = ((d - deg) * 60 - m) * 60
    return f"{sign}{deg:02d}d {m:02d}' {s:04.1f}\""



def load_ephemeris():
    try:
        eph = load("de421.bsp")
    except Exception as e:
        print(f"ERROR loading ephemeris: {e}", file=sys.stderr)
        print("Make sure you have an internet connection for the first run.")
        sys.exit(1)
    ts = load.timescale()
    return eph, ts

# ─────────────────────────────────────────────
#  BODY POSITION
# ─────────────────────────────────────────────

def get_body_position(eph, ts, name, t, observer):
    """Returns (ecl_lon_deg, ra_deg, dec_deg) apparent from observer at time t."""
    body = eph[SKYFIELD_NAMES[name]]
    astrometric = observer.at(t).observe(body).apparent()
    _, ecl_lon, _ = astrometric.frame_latlon(ecliptic_frame)
    ra, dec, _ = astrometric.radec()
    return ecl_lon.degrees % 360.0, ra._degrees % 360.0, dec.degrees

# ─────────────────────────────────────────────
#  RETROGRADE DETECTION
# ─────────────────────────────────────────────

# The Sun and Moon never go retrograde; no need to check them.
RETROGRADE_BODIES = {"Mercury", "Venus", "Mars", "Jupiter", "Saturn"}

def is_retrograde(eph, ts, name, t):
    """
    Return True if the body is currently in retrograde motion.

    Retrograde means the planet's apparent geocentric ecliptic longitude is
    decreasing (moving westward against the stars) rather than increasing.
    We detect this by comparing longitude 6 hours before and after t and
    checking the sign of the difference, accounting for the 0°/360° wrap.
    """
    if name not in RETROGRADE_BODIES:
        return False

    body   = eph[SKYFIELD_NAMES[name]]
    earth  = eph["earth"]
    dt     = 6 / 24  # 6 hours in days

    def ecl_lon_at(jd_offset):
        t_sample = ts.tt_jd(t.tt + jd_offset)
        astr = earth.at(t_sample).observe(body).apparent()
        _, lon, _ = astr.frame_latlon(ecliptic_frame)
        return lon.degrees

    lon_before = ecl_lon_at(-dt)
    lon_after  = ecl_lon_at(+dt)

    # Unwrap the difference across the 0°/360° boundary
    diff = (lon_after - lon_before + 180) % 360 - 180
    return diff < 0


# ─────────────────────────────────────────────
#  RISE / CULMINATION / SET  (via skyfield almanac)
# ─────────────────────────────────────────────

def find_events(eph, ts, name, date, observer, topos, tz):
    """
    Find rise, upper culmination (celestial noon), set, and lower culmination
    (celestial midnight) for a body on a given local date.

    observer = eph["earth"] + topos  (the full geocentric + surface vector)
    topos    = wgs84.latlon(...)     (the bare surface position)

    Upper culmination  — body crosses the meridian at its highest point above
                         the horizon. This is the body's personal "noon".
    Lower culmination  — body crosses the meridian at its lowest point below
                         the horizon (nadir). This is the body's personal "midnight".

    Returns (rise_utc, culmination_utc, set_utc, nadir_utc, status).
    Status is 'normal', 'circumpolar', or 'never'.
    """
    # Rise/set: 48h window (prev-day noon → next-day noon) so bodies that rose
    # before local midnight (e.g. Full Moon rising near sunset) are captured.
    # Transit uses a strict 24h window as before.
    local_start     = datetime.datetime(date.year, date.month, date.day,  0, 0, 0, tzinfo=tz)
    local_start_ext = local_start - datetime.timedelta(hours=12)
    local_end       = local_start + datetime.timedelta(hours=36)
    t0     = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t0_ext = ts.from_datetime(local_start_ext.astimezone(datetime.timezone.utc))
    t1     = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

    body = eph[SKYFIELD_NAMES[name]]

    # Horizon thresholds matching standard almanac conventions:
    #   Sun:     -0.8333° (refraction + solar disc upper limb)
    #   Moon:     0.125° (refraction + lunar disc, standard convention)
    #   Planets: -0.5667° (refraction only, point source)
    if name == "Sun":
        horizon_deg = -0.8333
    elif name == "Moon":
        horizon_deg = 0.125
    else:
        horizon_deg = -0.5667

    # --- Rise and Set ---
    # find_risings/find_settings take the combined observer vector and return
    # (times, flags) where flag=False means the body never actually crossed the
    # horizon (circumpolar or never-rises).
    rise_times, rise_flags = almanac.find_risings(observer, body, t0_ext, t1,
                                                   horizon_degrees=horizon_deg)
    set_times,  set_flags  = almanac.find_settings(observer, body, t0_ext, t1,
                                                    horizon_degrees=horizon_deg)

    # Discard grazing events where the body didn't truly cross the horizon.
    real_rises = [t.utc_datetime() for t, f in zip(rise_times, rise_flags) if f]
    real_sets  = [t.utc_datetime() for t, f in zip(set_times,  set_flags)  if f]

    # We want the rise/set pair that brackets TODAY's transit (culmination).
    # Using [0] naively can grab a cross-midnight set from the previous night's
    # arc (e.g. Jupiter already up at midnight, sets at 04:02, then rises again
    # at 13:20 — real_sets[0] = 04:02 this morning, which is before tonight).
    # Strategy: find today's transit first (24h window), then pick the last rise
    # before it and the first set after it.
    local_end_24h = datetime.datetime(date.year, date.month, date.day, 23, 59, 59, tzinfo=tz)
    t1_24h = ts.from_datetime(local_end_24h.astimezone(datetime.timezone.utc))
    f_meridian = almanac.meridian_transits(eph, body, topos)
    trans_times_all, trans_events_all = almanac.find_discrete(t0, t1_24h, f_meridian)

    culmination_utc = None
    nadir_utc       = None
    for t, event in zip(trans_times_all, trans_events_all):
        if event == 1 and culmination_utc is None:
            culmination_utc = t.utc_datetime()
        elif event == 0 and nadir_utc is None:
            nadir_utc = t.utc_datetime()

    if culmination_utc is not None:
        # Last rise at or before the transit
        rises_before = [r for r in real_rises if r <= culmination_utc]
        rise_utc = rises_before[-1] if rises_before else None
        # First set after the transit
        sets_after = [s for s in real_sets if s > culmination_utc]
        set_utc = sets_after[0] if sets_after else None
    else:
        # No transit today — fall back to first rise/set in the window
        rise_utc = real_rises[0] if real_rises else None
        set_utc  = real_sets[0]  if real_sets  else None

    # (culmination_utc and nadir_utc already computed above alongside rise/set)

    # --- Circumpolar / never-rises detection ---
    if rise_utc is None and set_utc is None:
        local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
        t_noon = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))
        alt, _, _ = observer.at(t_noon).observe(body).apparent().altaz()
        status = "circumpolar" if alt.degrees > horizon_deg else "never"
    else:
        status = "normal"

    return rise_utc, culmination_utc, set_utc, nadir_utc, status

# ─────────────────────────────────────────────
#  MOON PHASE
# ─────────────────────────────────────────────

def get_moon_phase(eph, ts, t):
    earth = eph["earth"]
    _, sun_lon, _  = earth.at(t).observe(eph["sun"]).apparent().frame_latlon(ecliptic_frame)
    _, moon_lon, _ = earth.at(t).observe(eph["moon"]).apparent().frame_latlon(ecliptic_frame)
    elongation = (moon_lon.degrees - sun_lon.degrees) % 360.0
    illumination = (1 - math.cos(math.radians(elongation))) / 2 * 100

    if elongation < 22.5:    phase = "🌑 New Moon"
    elif elongation < 67.5:  phase = "🌒 Waxing Crescent"
    elif elongation < 112.5: phase = "🌓 First Quarter"
    elif elongation < 157.5: phase = "🌔 Waxing Gibbous"
    elif elongation < 202.5: phase = "🌕 Full Moon"
    elif elongation < 247.5: phase = "🌖 Waning Gibbous"
    elif elongation < 292.5: phase = "🌗 Last Quarter"
    elif elongation < 337.5: phase = "🌘 Waning Crescent"
    else:                    phase = "🌑 New Moon"

    return phase, round(illumination, 1)

# ─────────────────────────────────────────────
#  ECLIPSE DETECTION  (via skyfield almanac)
# ─────────────────────────────────────────────

LUNAR_ECLIPSE_TYPES = {0: "Penumbral", 1: "Partial", 2: "Total"}

def check_eclipses(eph, ts, date):
    """
    Check for any solar or lunar eclipses on the given date.
    Lunar eclipses use skyfield.eclipselib.lunar_eclipses().
    Solar eclipses use almanac.find_discrete() with a custom shadow function,
    since skyfield has no built-in solar eclipse finder.
    Returns a list of warning strings (empty if none).
    """
    warnings = []

    # Search ±2 days so eclipses peaking near midnight aren't missed.
    d0 = date - datetime.timedelta(days=2)
    d1 = date + datetime.timedelta(days=2)
    t0 = ts.utc(d0.year, d0.month, d0.day)
    t1 = ts.utc(d1.year, d1.month, d1.day)

    # --- Lunar eclipses (skyfield.eclipselib) ---
    eclipse_times, eclipse_types, _ = lunar_eclipses(t0, t1, eph)
    for t_ecl, etype in zip(eclipse_times, eclipse_types):
        if t_ecl.utc_datetime().date() == date:
            kind = LUNAR_ECLIPSE_TYPES.get(int(etype), "Unknown")
            warnings.append(f"🌕 LUNAR ECLIPSE today — {kind}")

    # --- Solar eclipses (almanac.find_discrete with custom function) ---
    # A solar eclipse occurs when the Moon's penumbral or umbral shadow crosses
    # Earth's surface, i.e. when the Sun–Moon angular separation (as seen from
    # Earth's centre) is less than the sum of their apparent radii (~1.5°).
    # We build a discrete step function that is 1 inside that threshold and 0
    # outside, then let find_discrete locate the entry/exit crossings.
    earth = eph["earth"]
    sun   = eph["sun"]
    moon  = eph["moon"]

    def solar_eclipse_possible(t):
        e = earth.at(t)
        s = e.observe(sun).apparent()
        m = e.observe(moon).apparent()
        return m.separation_from(s).degrees < 1.5

    solar_eclipse_possible.step_days = 1.0  # check at most once per day

    eclipse_events, eclipse_flags = almanac.find_discrete(t0, t1, solar_eclipse_possible)
    for t_ecl, flag in zip(eclipse_events, eclipse_flags):
        # flag=1 means we just entered the eclipse window (separation dropped below 1.5°)
        if flag and t_ecl.utc_datetime().date() == date:
            warnings.append("☀️  SOLAR ECLIPSE possible today — Moon's shadow near Earth")

    return warnings

# ─────────────────────────────────────────────
#  CONJUNCTIONS
# ─────────────────────────────────────────────

def check_conjunctions(positions, threshold=8.0):
    """
    Return list of (a, b, separation_deg, aspect) for each planet pair.
    aspect is "conj" (within threshold of 0°) or "opp" (within threshold of 180°).
    """
    names = list(positions.keys())
    results = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            diff = abs(positions[a] - positions[b]) % 360
            if diff > 180:
                diff = 360 - diff
            # diff is now the shortest arc (0–180°)
            if diff <= threshold:
                results.append((a, b, round(diff, 2), "conj"))
            elif diff >= 180 - threshold:
                opp_diff = round(180 - diff, 2)
                results.append((a, b, opp_diff, "opp"))
    return results

# ─────────────────────────────────────────────
#  NIGHT VISIBILITY & NEXT-NIGHT-TRANSIT HELPERS
# ─────────────────────────────────────────────

def night_window(sunrise_utc, sunset_utc, date, tz, ts, observer, sun_body):
    """
    Return (night_start_utc, night_end_utc) for the night that BEGINS on `date`
    (i.e. after that day's sunset until the following morning's sunrise).

    sunset_utc  — today's sunset (may be None for polar regions)
    sunrise_utc — today's sunrise (may be None); we need tomorrow's sunrise

    Returns (None, None) for polar summer (no night) or polar winter (no day).
    """
    # Compute tomorrow's sunrise
    tomorrow = date + datetime.timedelta(days=1)
    t_tmrw_start = ts.from_datetime(
        datetime.datetime(tomorrow.year, tomorrow.month, tomorrow.day,
                          0, 0, 0, tzinfo=tz).astimezone(datetime.timezone.utc))
    t_tmrw_end = ts.from_datetime(
        datetime.datetime(tomorrow.year, tomorrow.month, tomorrow.day,
                          23, 59, 59, tzinfo=tz).astimezone(datetime.timezone.utc))
    tmrw_rise_times, tmrw_rise_flags = almanac.find_risings(
        observer, sun_body, t_tmrw_start, t_tmrw_end, horizon_degrees=-0.8333)
    real_tmrw_rises = [t.utc_datetime() for t, f in zip(tmrw_rise_times, tmrw_rise_flags) if f]
    tomorrow_sunrise_utc = real_tmrw_rises[0] if real_tmrw_rises else None

    night_start = sunset_utc          # tonight's sunset
    night_end   = tomorrow_sunrise_utc # tomorrow's sunrise

    if night_start is None or night_end is None:
        return None, None
    if night_end <= night_start:
        return None, None
    return night_start, night_end


def planet_night_visibility(rise_utc, set_utc, status, night_start, night_end):
    """
    Given a planet's rise/set and the night window [night_start, night_end],
    return (vis_start_utc, vis_end_utc) for the overlap, or (None, None).

    All four datetimes are UTC-aware.  rise_utc / set_utc come from a 36-hour
    search window so cross-midnight sets are present when they exist.

    Cases handled:
      - Rises during day, sets after midnight  → NVIS = sunset,    END = set or sunrise
      - Rises after sunset, sets after sunrise → NVIS = rise,      END = sunrise
      - Rises and sets entirely within night   → NVIS = rise,      END = set
      - Rises and sets entirely during day     → no night overlap  → (None, None)
      - Circumpolar                            → whole night
      - Never rises                            → (None, None)
    """
    if night_start is None or night_end is None:
        return None, None
    if status == "never":
        return None, None
    if status == "circumpolar":
        return night_start, night_end

    # Ensure UTC-aware for comparison
    def _utc(dt):
        if dt is None:
            return None
        return dt if dt.tzinfo else dt.replace(tzinfo=datetime.timezone.utc)

    rise  = _utc(rise_utc)
    set_  = _utc(set_utc)
    ns    = _utc(night_start)
    ne    = _utc(night_end)

    # Planet is above horizon during the night if:
    #   rise < night_end  AND  (set is None OR set > night_start)
    # (set None means it rose but hasn't set within the search window — treat as still up)
    if rise is not None and rise >= ne:
        return None, None   # rises after night ends
    if set_ is not None and set_ <= ns:
        return None, None   # sets before night starts

    vis_start = max(rise, ns)  if rise  is not None else ns
    vis_end   = min(set_, ne)  if set_  is not None else ne

    if vis_end <= vis_start:
        return None, None
    return vis_start, vis_end


def night_peak_altitude(ts, observer, body, night_start_utc, night_end_utc):
    """
    Find the time of peak altitude within the night window [night_start_utc, night_end_utc]
    using a ternary search. Returns the skyfield Time object of peak altitude,
    or None if the night window is invalid.
    """
    if night_start_utc is None or night_end_utc is None:
        return None
    t_lo = ts.from_datetime(night_start_utc.replace(tzinfo=datetime.timezone.utc))
    t_hi = ts.from_datetime(night_end_utc.replace(tzinfo=datetime.timezone.utc))
    for _ in range(60):
        span = t_hi.tt - t_lo.tt
        if span < 1e-8:
            break
        m1 = ts.tt_jd(t_lo.tt + span / 3)
        m2 = ts.tt_jd(t_hi.tt - span / 3)
        a1 = observer.at(m1).observe(body).apparent().altaz()[0].degrees
        a2 = observer.at(m2).observe(body).apparent().altaz()[0].degrees
        if a1 < a2:
            t_lo = m1
        else:
            t_hi = m2
    return ts.tt_jd((t_lo.tt + t_hi.tt) / 2)


def find_next_night_transit_outer(eph, ts, name, start_date, observer, topos, tz, max_days=366):
    """
    For slow outer planets (Jupiter, Saturn) whose transit drifts only ~4
    minutes per day: collect ALL upper transits over max_days in a single
    skyfield call, then walk through them in order and return the first one
    whose UTC time falls within the local night window (sunset → next sunrise).

    This avoids the day-by-day loop that breaks when the planet is near solar
    conjunction and below the horizon every night for weeks at a time.
    """
    earth    = eph["earth"]
    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    body     = eph[SKYFIELD_NAMES[name]]

    t_start = ts.from_datetime(
        datetime.datetime(start_date.year, start_date.month, start_date.day,
                          0, 0, 0, tzinfo=tz).astimezone(datetime.timezone.utc))
    t_end   = ts.from_datetime(
        datetime.datetime(start_date.year, start_date.month, start_date.day,
                          0, 0, 0, tzinfo=tz).astimezone(datetime.timezone.utc)
        + datetime.timedelta(days=max_days))

    all_transits = almanac.find_transits(observer, body, t_start, t_end)

    for transit_t in all_transits:
        transit_utc = transit_t.utc_datetime()
        # The local date on which this transit falls
        local_dt = transit_utc.astimezone(tz)
        # Night window starts the evening of the day before the transit
        # if the transit is after midnight, or the same evening if before.
        # Simplest: check the night whose evening is transit_date - 1 day
        # AND the night whose evening is transit_date itself.
        for day_offset in (-1, 0):
            d = local_dt.date() + datetime.timedelta(days=day_offset)
            local_start = datetime.datetime(d.year, d.month, d.day, 0, 0, 0, tzinfo=tz)
            local_end   = datetime.datetime(d.year, d.month, d.day, 23, 59, 59, tzinfo=tz)
            t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
            t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

            ss_times, ss_flags = almanac.find_settings(observer, sun_body, t0, t1,
                                                        horizon_degrees=-0.8333)
            sr_times, sr_flags = almanac.find_risings(observer, sun_body, t0, t1,
                                                       horizon_degrees=-0.8333)
            real_ss = [t.utc_datetime() for t, f in zip(ss_times, ss_flags) if f]
            real_sr = [t.utc_datetime() for t, f in zip(sr_times, sr_flags) if f]
            sunset_utc  = real_ss[0] if real_ss else None
            sunrise_utc = real_sr[0] if real_sr else None

            night_start_utc, night_end_utc = night_window(
                sunrise_utc, sunset_utc, d, tz, ts, observer, sun_body)

            if night_start_utc is None or night_end_utc is None:
                continue
            if night_start_utc <= transit_utc <= night_end_utc:
                # Found a night transit — collect position and return
                astr = earth.at(transit_t).observe(body).apparent()
                _, ecl_lon_obj, _ = astr.frame_latlon(ecliptic_frame)
                ecl_lon = ecl_lon_obj.degrees % 360.0
                return dict(date=d, peak_utc=transit_utc, ecl_lon=ecl_lon,
                            is_transit=True, full_moon=False)

    return None


def find_next_night_peak(eph, ts, name, start_date, observer, topos, tz, max_days=366):
    """
    Scan forward from start_date to find the next night the body is visible,
    and return its peak altitude time during that night window.

    The night window is sunset(day d) → sunrise(day d+1).  We search for an
    upper transit *within that exact window* (not within the calendar day) so
    that post-midnight transits are found correctly.

    If a transit falls in the night window  → is_transit=True, peak=transit.
    If no transit in the window             → sample altitude at 30-minute
        intervals across the night window and take the highest above-horizon
        sample.  This handles planets that are not unimodal in altitude (e.g.
        a planet that sets just after sunset and rises again before dawn —
        ternary search would converge on the wrong hump).

    For the Moon the function scans until it finds a Full Moon night
    (elongation 165–195°).  For all other bodies it returns the first night
    the body has any above-horizon time.

    Returns a dict:
        date        — local calendar date on which the night begins
        peak_utc    — UTC datetime of peak altitude during the night
        ecl_lon     — ecliptic longitude at peak (degrees)
        is_transit  — True if peak is a meridian transit
        full_moon   — True if Moon is near Full at peak time
    Returns None if no qualifying night is found within max_days.
    """
    # Outer planets (Mars, Jupiter, Saturn) can oppose the Sun and transit at
    # midnight.  Near conjunction they're invisible for weeks.  Enumerate all
    # their transits over the full window in one skyfield call rather than the
    # day-by-day loop, which breaks near conjunction.
    if name in ("Mars", "Jupiter", "Saturn"):
        return find_next_night_transit_outer(
            eph, ts, name, start_date, observer, topos, tz, max_days)

    earth    = eph["earth"]
    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    body     = eph[SKYFIELD_NAMES[name]]

    for offset in range(max_days):
        d = start_date + datetime.timedelta(days=offset)

        # Build the day window to find sunset
        local_start = datetime.datetime(d.year, d.month, d.day, 0, 0, 0, tzinfo=tz)
        local_end   = datetime.datetime(d.year, d.month, d.day, 23, 59, 59, tzinfo=tz)
        t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
        t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

        ss_times, ss_flags = almanac.find_settings(observer, sun_body, t0, t1,
                                                    horizon_degrees=-0.8333)
        real_ss = [t.utc_datetime() for t, f in zip(ss_times, ss_flags) if f]
        sunset_utc = real_ss[0] if real_ss else None

        sr_times, sr_flags = almanac.find_risings(observer, sun_body, t0, t1,
                                                   horizon_degrees=-0.8333)
        real_sr = [t.utc_datetime() for t, f in zip(sr_times, sr_flags) if f]
        sunrise_utc = real_sr[0] if real_sr else None

        night_start_utc, night_end_utc = night_window(
            sunrise_utc, sunset_utc, d, tz, ts, observer, sun_body)

        if night_start_utc is None:
            continue  # polar summer — no night this day

        # Search for a transit within the night window (sunset → next sunrise).
        # Using the night window as the search range catches post-midnight transits.
        t_night_start = ts.from_datetime(
            night_start_utc.replace(tzinfo=datetime.timezone.utc))
        t_night_end   = ts.from_datetime(
            night_end_utc.replace(tzinfo=datetime.timezone.utc))

        trans_times = almanac.find_transits(observer, body, t_night_start, t_night_end)
        if len(trans_times) > 0:
            peak_t     = trans_times[0]
            is_transit = True
        else:
            # No transit in the night window.  Sample altitude at 30-min
            # intervals across the night and find the highest above-horizon
            # point.  Sampling avoids the unimodal assumption of ternary search
            # — a planet near solar conjunction may set right after sunset and
            # rise again just before dawn, giving two humps in the altitude
            # curve; ternary search would converge on the trough between them.
            night_duration_days = (
                (night_end_utc - night_start_utc).total_seconds() / 86400.0)
            n_steps   = max(2, int(night_duration_days * 48))  # ~30-min steps
            step_size = night_duration_days / n_steps

            best_alt = -90.0
            best_t   = None
            for step in range(n_steps + 1):
                t_sample = ts.tt_jd(t_night_start.tt + step * step_size)
                alt_deg  = observer.at(t_sample).observe(body).apparent().altaz()[0].degrees
                if alt_deg > best_alt:
                    best_alt = alt_deg
                    best_t   = t_sample

            if best_t is None or best_alt <= 0:
                continue  # planet below horizon all night — try next day

            # Refine the best sample with a short ternary search in a ±1-hour
            # window around it, now safe because we've isolated the correct hump
            lo_tt = best_t.tt - 1 / 24
            hi_tt = best_t.tt + 1 / 24
            # Clamp to night window
            lo_tt = max(lo_tt, t_night_start.tt)
            hi_tt = min(hi_tt, t_night_end.tt)
            for _ in range(40):
                span = hi_tt - lo_tt
                if span < 1e-7:
                    break
                m1 = ts.tt_jd(lo_tt + span / 3)
                m2 = ts.tt_jd(hi_tt - span / 3)
                a1 = observer.at(m1).observe(body).apparent().altaz()[0].degrees
                a2 = observer.at(m2).observe(body).apparent().altaz()[0].degrees
                if a1 < a2:
                    lo_tt = lo_tt + span / 3
                else:
                    hi_tt = hi_tt - span / 3
            peak_t     = ts.tt_jd((lo_tt + hi_tt) / 2)
            is_transit = False

        peak_utc = peak_t.utc_datetime()

        # Ecliptic longitude at peak
        astr = earth.at(peak_t).observe(body).apparent()
        _, ecl_lon_obj, _ = astr.frame_latlon(ecliptic_frame)
        ecl_lon = ecl_lon_obj.degrees % 360.0

        # Full moon check
        full_moon = False
        if name == "Moon":
            _, sun_lon_obj,  _ = (earth.at(peak_t)
                                  .observe(sun_body).apparent()
                                  .frame_latlon(ecliptic_frame))
            elongation = (ecl_lon - sun_lon_obj.degrees) % 360.0
            full_moon  = 165 <= elongation <= 195
            if not full_moon:
                continue  # keep scanning until we find a Full Moon night

        return dict(date=d, peak_utc=peak_utc, ecl_lon=ecl_lon,
                    is_transit=is_transit, full_moon=full_moon)

    return None



def find_next_night_peak_moon_phase(eph, ts, start_date, observer, topos, tz,
                                     elongation_lo, elongation_hi, max_days=366):
    """
    Generic version of find_next_night_peak for the Moon, scanning for a night
    where the Moon's elongation falls within [elongation_lo, elongation_hi].
    Used for Full Moon (165–195) and New Moon (~0°: 345–15, i.e. < 15 or > 345).
    Returns same dict as find_next_night_peak, or None.
    """
    earth    = eph["earth"]
    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    body     = eph[SKYFIELD_NAMES["Moon"]]

    for offset in range(max_days):
        d = start_date + datetime.timedelta(days=offset)

        local_start = datetime.datetime(d.year, d.month, d.day, 0, 0, 0, tzinfo=tz)
        local_end   = datetime.datetime(d.year, d.month, d.day, 23, 59, 59, tzinfo=tz)
        t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
        t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

        ss_times, ss_flags = almanac.find_settings(observer, sun_body, t0, t1,
                                                    horizon_degrees=-0.8333)
        real_ss = [t.utc_datetime() for t, f in zip(ss_times, ss_flags) if f]
        sunset_utc = real_ss[0] if real_ss else None

        sr_times, sr_flags = almanac.find_risings(observer, sun_body, t0, t1,
                                                   horizon_degrees=-0.8333)
        real_sr = [t.utc_datetime() for t, f in zip(sr_times, sr_flags) if f]
        sunrise_utc = real_sr[0] if real_sr else None

        night_start_utc, night_end_utc = night_window(
            sunrise_utc, sunset_utc, d, tz, ts, observer, sun_body)
        if night_start_utc is None:
            continue

        t_night_start = ts.from_datetime(
            night_start_utc.replace(tzinfo=datetime.timezone.utc))
        t_night_end   = ts.from_datetime(
            night_end_utc.replace(tzinfo=datetime.timezone.utc))

        trans_times = almanac.find_transits(observer, body, t_night_start, t_night_end)
        if len(trans_times) > 0:
            peak_t     = trans_times[0]
            is_transit = True
        else:
            night_duration_days = (
                (night_end_utc - night_start_utc).total_seconds() / 86400.0)
            n_steps   = max(2, int(night_duration_days * 48))
            step_size = night_duration_days / n_steps
            best_alt = -90.0
            best_t   = None
            for step in range(n_steps + 1):
                t_sample = ts.tt_jd(t_night_start.tt + step * step_size)
                alt_deg  = observer.at(t_sample).observe(body).apparent().altaz()[0].degrees
                if alt_deg > best_alt:
                    best_alt = alt_deg
                    best_t   = t_sample
            if best_t is None or best_alt <= 0:
                continue
            lo_tt = max(best_t.tt - 1/24, t_night_start.tt)
            hi_tt = min(best_t.tt + 1/24, t_night_end.tt)
            for _ in range(40):
                span = hi_tt - lo_tt
                if span < 1e-7:
                    break
                m1 = ts.tt_jd(lo_tt + span / 3)
                m2 = ts.tt_jd(hi_tt - span / 3)
                a1 = observer.at(m1).observe(body).apparent().altaz()[0].degrees
                a2 = observer.at(m2).observe(body).apparent().altaz()[0].degrees
                if a1 < a2:
                    lo_tt = lo_tt + span / 3
                else:
                    hi_tt = hi_tt - span / 3
            peak_t     = ts.tt_jd((lo_tt + hi_tt) / 2)
            is_transit = False

        # Check elongation at peak
        astr = earth.at(peak_t).observe(body).apparent()
        _, ecl_lon_obj, _ = astr.frame_latlon(ecliptic_frame)
        ecl_lon = ecl_lon_obj.degrees % 360.0

        _, sun_lon_obj, _ = (earth.at(peak_t).observe(sun_body).apparent()
                             .frame_latlon(ecliptic_frame))
        elongation = (ecl_lon - sun_lon_obj.degrees) % 360.0

        # Check if elongation falls in the requested window
        # For New Moon the window wraps around 0: (345–360) or (0–15)
        if elongation_lo <= elongation_hi:
            in_window = elongation_lo <= elongation <= elongation_hi
        else:  # wrapping window e.g. 345–15
            in_window = elongation >= elongation_lo or elongation <= elongation_hi

        if not in_window:
            continue

        return dict(date=d, peak_utc=peak_t.utc_datetime(), ecl_lon=ecl_lon,
                    is_transit=is_transit, full_moon=(165 <= elongation <= 195))

    return None


# ─────────────────────────────────────────────
#  MAIN REPORT
# ─────────────────────────────────────────────

def print_report(eph, ts, date, lat, lon, tz):
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
    utc_offset = local_noon.utcoffset().total_seconds() / 3600.0
    t_noon     = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))

    hdr_width = 70

    print()
    print()
    print("=" * hdr_width)
    print(f"  ASTRO MAGICK ALMANAC  --  {date.strftime('%A, %B %d, %Y')}")
    print("=" * hdr_width)
    print(f"  Location: {lat:.4f}N, {lon:.4f}E  |  {tz.key}  (UTC{utc_offset:+.1f})")
    print(f"  All times shown in local time")
    print()
    print()

    phase, illum = get_moon_phase(eph, ts, t_noon)
    print(f"  MOON PHASE:  {phase}  ({illum}% illuminated)")
    print()
    print()

    eclipse_warnings = check_eclipses(eph, ts, date)
    for warning in eclipse_warnings:
        print(f"  ⚠️  {warning}")
    if eclipse_warnings:
        print()

    # Search a 36-hour window starting at local midnight so that planets
    # which rise during the day and set after midnight (e.g. Jupiter) still
    # have their set time found.  The extra 12 hours beyond local midnight
    # is trimmed to the next-day noon so transits beyond that are ignored.
    local_start = datetime.datetime(date.year, date.month, date.day,  0, 0, 0, tzinfo=tz)
    local_end   = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz) + datetime.timedelta(days=1)
    t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

    # Pre-compute sun rise/set and night window for this date
    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    sun_rise_times, sun_rise_flags = almanac.find_risings(observer,  sun_body, t0, t1, horizon_degrees=-0.8333)
    sun_set_times,  sun_set_flags  = almanac.find_settings(observer, sun_body, t0, t1, horizon_degrees=-0.8333)
    real_sunrises = [t.utc_datetime() for t, f in zip(sun_rise_times, sun_rise_flags) if f]
    real_sunsets  = [t.utc_datetime() for t, f in zip(sun_set_times,  sun_set_flags)  if f]
    sunrise_utc = real_sunrises[0] if real_sunrises else None
    sunset_utc  = real_sunsets[0]  if real_sunsets  else None

    night_start, night_end = night_window(
        sunrise_utc, sunset_utc, date, tz, ts, observer, sun_body)

    def sun_up_at(dt_utc):
        """True if the Sun is above the horizon at the given UTC datetime."""
        if dt_utc is None:
            return None
        if sunrise_utc is not None and sunset_utc is not None:
            return sunrise_utc <= dt_utc <= sunset_utc
        t_check = ts.from_datetime(dt_utc.replace(tzinfo=datetime.timezone.utc))
        alt, _, _ = observer.at(t_check).observe(sun_body).apparent().altaz()
        return alt.degrees > -0.8333

    def transit_tag(dt_utc):
        """[D] if Sun is up (daytime), [N] if not (nighttime). Pure ASCII, always 3 chars."""
        if dt_utc is None:
            return "   "
        return "[D]" if sun_up_at(dt_utc) else "[N]"

    # All column content is pure ASCII for reliable alignment.
    # Decorative planet symbol printed as fixed prefix, not inside padded field.
    # [D] = daytime (Sun above horizon), [N] = nighttime
    # Column widths — header and data rows use identical format spec
    # so they cannot diverge.  All content is plain ASCII.
    W = dict(body=11, sign=13, deg=6, rx=3, const=17, rise=6,
             transit=9, set_=6, anti=11, nvis=5, end=5)

    def fmt_row(body, sign, deg, rx, const, rise, transit, set_, anti, nvis, end, note=''):
        return (f"  {body:<{W['body']}} {sign:<{W['sign']}} {deg:>{W['deg']}}"
                f"{rx:<{W['rx']}} {const:<{W['const']}} {rise:>{W['rise']}}"
                f" {transit:>{W['transit']}} {set_:>{W['set_']}} {anti:>{W['anti']}}"
                f"  {nvis:>{W['nvis']}}  {end:>{W['end']}}"
                + note)

    hdr = fmt_row('BODY','SIGN','DEG','','CONSTELLATION    ','RISE','TRANSIT','SET','ANTITRANSIT','NVIS','END')
    width = len(hdr)
    bar   = "-" * width
    print(f"  POSITIONS  (tropical zodiac + IAU constellation)")
    print(bar)
    print(hdr)
    print(bar)

    bodies_lon = {}
    bodies_rx  = {}

    for name in ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
        ecl_lon, _, _ = get_body_position(eph, ts, name, t_noon, observer)
        sign        = zodiac_sign(ecl_lon)
        symbol      = PLANET_SYMBOLS[name]
        retrograde  = is_retrograde(eph, ts, name, t_noon)
        rx_str      = " Rx" if retrograde else "   "
        deg_in_sign = ecl_lon % 30

        rise_utc, culmination_utc, set_utc, nadir_utc, status = find_events(
            eph, ts, name, date, observer, topos, tz
        )

        if status == "circumpolar":
            rise_str = set_str = " ----"
            note = "  (*) circumpolar"
        elif status == "never":
            rise_str = set_str = " ----"
            note = "  (-) never rises"
        else:
            if rise_utc:
                _midnight_utc = datetime.datetime(date.year, date.month, date.day,
                                                  0, 0, 0, tzinfo=tz).astimezone(datetime.timezone.utc)
                _rise_u = rise_utc if rise_utc.tzinfo else rise_utc.replace(tzinfo=datetime.timezone.utc)
                rise_str = ('<' if _rise_u < _midnight_utc else '') + fmt_time(rise_utc, tz)
            else:
                rise_str = ' ----'
            set_str  = fmt_time(set_utc, tz) if set_utc else ' ----'
            note = ""

        cul_tag = transit_tag(culmination_utc)
        nad_tag = transit_tag(nadir_utc)
        cul_str = f"{cul_tag}{fmt_time(culmination_utc, tz)}"   # e.g. "[D]12:21"
        nad_str = f"{nad_tag}{fmt_time(nadir_utc, tz)}"         # e.g. "[N]00:21"

        vis_start, vis_end = planet_night_visibility(
            rise_utc, set_utc, status, night_start, night_end)
        vis_start_str = fmt_time(vis_start, tz) if vis_start else " ----"
        vis_end_str   = fmt_time(vis_end,   tz) if vis_end   else " ----"

        constellation, const_pct = astronomical_constellation(ecl_lon)
        const_str = f"{constellation} {const_pct}%"
        print(fmt_row(name, sign, f"{deg_in_sign:.1f}", rx_str, const_str,
                       rise_str, cul_str, set_str, nad_str,
                       vis_start_str, vis_end_str, note))
        bodies_lon[name] = ecl_lon
        bodies_rx[name]  = retrograde

    print(bar)

    aspects = check_conjunctions(bodies_lon)
    if aspects:
        print()
        print("  CONJUNCTIONS & OPPOSITIONS (within 8 deg of exact):")
        for a, b, diff, aspect in aspects:
            label = "conj" if aspect == "conj" else "opp "
            line = f"    {PLANET_SYMBOLS[a]} {a}  {label}  {PLANET_SYMBOLS[b]} {b}  -- {diff} deg from exact"
            if diff <= 3.0:
                line += "  [very tight]"
            print(line)
            ap_text = format_approach(
                aspect_approach(eph, ts, observer, a, b, aspect, t_noon), tz)
            if ap_text:
                print(f"        {ap_text}")
        print("  closing/widening = nearing or leaving exact, as of local noon;")
        print("  'true offset' = actual on-sky distance from exact (includes latitude)")

    print()
    print()
    print("=" * hdr_width)
    print()
    print()

# ─────────────────────────────────────────────
#  ASTRONOMICAL POSITIONS REPORT
# ─────────────────────────────────────────────

def print_night_transit_report(eph, ts, start_date, lat, lon, tz):
    """
    For each planet, find the next night on which it is visible and show the
    time of its highest point in the sky during that night.

    If the planet's upper transit falls within the night window, that is the
    peak — labelled TRANSIT. Otherwise the peak is wherever the planet reaches
    maximum altitude during darkness — labelled NIGHT PEAK (not a transit).
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    # Same idea: define widths once, build header and rows with identical spec.
    NW = dict(body=11, date=12, time=5, sign=13, deg=6, const=17, type_=14)

    def fmt_nt(body, date, time, sign, deg, const, type_=''):
        base = (f"  {body:<{NW['body']}} {date:<{NW['date']}} {time:>{NW['time']}}"
                f"  {sign:<{NW['sign']}} {deg:>{NW['deg']}}"
                f"  {const:<{NW['const']}}")
        if type_:
            return base + f"  {type_:<{NW['type_']}}"
        return base

    nt_hdr = fmt_nt('BODY', 'DATE', 'TIME', 'SIGN', 'DEG', 'CONSTELLATION    ')
    nt_width = len(nt_hdr)
    bar    = "-" * nt_width

    print()
    print()
    print("=" * nt_width)
    print(f"  NEXT NIGHT PEAK  (scanning up to 366 days from {start_date})")
    print("=" * nt_width)
    print(nt_hdr)
    print(bar)

    # Bodies in order; Moon generates 3 rows
    planet_list = ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]
    for name in planet_list:
        if name == "Sun":
            print(fmt_nt('Sun', '---', '---', '---', '---', '---', 'always daytime'))
            continue

        if name == "Moon":
            # Row 1: generic Moon (any phase, first visible night)
            result_any = find_next_night_peak_moon_phase(
                eph, ts, start_date, observer, topos, tz,
                elongation_lo=0, elongation_hi=360)
            if result_any:
                sign        = zodiac_sign(result_any["ecl_lon"])
                deg_in_sign = result_any["ecl_lon"] % 30
                con, cpct   = astronomical_constellation(result_any["ecl_lon"])
                date_str    = result_any["date"].strftime("%a %b %d")
                time_str    = fmt_time(result_any["peak_utc"], tz)
                type_str    = "transit   " if result_any["is_transit"] else "night peak"
                print(fmt_nt("Moon", date_str, time_str, sign, f"{deg_in_sign:.1f}", f"{con} {cpct}%", type_str))
            else:
                print(f"  {'Moon':<{NW['body']}} no visibility in 366 days")

            # Row 2: Full Moon
            result_full = find_next_night_peak_moon_phase(
                eph, ts, start_date, observer, topos, tz,
                elongation_lo=165, elongation_hi=195)
            if result_full:
                sign        = zodiac_sign(result_full["ecl_lon"])
                deg_in_sign = result_full["ecl_lon"] % 30
                con, cpct   = astronomical_constellation(result_full["ecl_lon"])
                date_str    = result_full["date"].strftime("%a %b %d")
                time_str    = fmt_time(result_full["peak_utc"], tz)
                type_str    = "transit   " if result_full["is_transit"] else "night peak"
                print(fmt_nt("Full Moon", date_str, time_str, sign, f"{deg_in_sign:.1f}", f"{con} {cpct}%", type_str))
            else:
                print(f"  {'Full Moon':<{NW['body']}} none in 366 days")

            # Row 3: New Moon (elongation near 0°: wrapping window 345–15)
            result_new = find_next_night_peak_moon_phase(
                eph, ts, start_date, observer, topos, tz,
                elongation_lo=345, elongation_hi=15)
            if result_new:
                sign        = zodiac_sign(result_new["ecl_lon"])
                deg_in_sign = result_new["ecl_lon"] % 30
                con, cpct   = astronomical_constellation(result_new["ecl_lon"])
                date_str    = result_new["date"].strftime("%a %b %d")
                time_str    = fmt_time(result_new["peak_utc"], tz)
                type_str    = "transit   " if result_new["is_transit"] else "night peak"
                print(fmt_nt("New Moon", date_str, time_str, sign, f"{deg_in_sign:.1f}", f"{con} {cpct}%", type_str))
            else:
                print(f"  {'New Moon':<{NW['body']}} none in 366 days")
            continue

        if name in ("Venus", "Mercury"):
            result = find_next_night_peak(eph, ts, name, start_date, observer, topos, tz)
            if result is None:
                print(f"  {name:<{NW['body']}} no night visibility in 366 days")
            else:
                sign        = zodiac_sign(result["ecl_lon"])
                deg_in_sign = result["ecl_lon"] % 30
                con, cpct   = astronomical_constellation(result["ecl_lon"])
                date_str    = result["date"].strftime("%a %b %d")
                time_str    = fmt_time(result["peak_utc"], tz)
                print(fmt_nt(name, date_str, time_str, sign, f"{deg_in_sign:.1f}", f"{con} {cpct}%", 'night peak'))
            continue

        result = find_next_night_peak(eph, ts, name, start_date, observer, topos, tz)
        if result is None:
            print(f"  {name:<{NW['body']}} no visibility in 366 days")
            continue
        sign        = zodiac_sign(result["ecl_lon"])
        deg_in_sign = result["ecl_lon"] % 30
        con, cpct   = astronomical_constellation(result["ecl_lon"])
        date_str    = result["date"].strftime("%a %b %d")
        time_str    = fmt_time(result["peak_utc"], tz)
        type_str    = "transit   " if result["is_transit"] else "night peak"
        print(fmt_nt(name, date_str, time_str, sign, f"{deg_in_sign:.1f}", f"{con} {cpct}%", type_str))

    print(bar)
    print(f"  transit    = upper meridian crossing (highest possible point)")
    print(f"  night peak = highest altitude during darkness (transit is in daytime)")
    print(f"  CONSTELLATION = IAU boundary (J2000 ecliptic)")
    print()
    print()
    print("=" * nt_width)
    print()
    print()


CONFIG_PATH = pathlib.Path("astro_magick.cfg")
DEFAULT_CONFIG = """\
[location]
latitude  = 37.3382
longitude = -121.8863
name      = San Jose, CA

[time]
timezone = America/Los_Angeles
"""

def load_config():
    """
    Load settings from astro_magick.cfg in the current directory.
    If the file does not exist, write it with the default values and return them.
    Returns (lat, lon, timezone_str).
    """
    if not CONFIG_PATH.exists():
        CONFIG_PATH.write_text(DEFAULT_CONFIG)
        print(f"Created default config file: {CONFIG_PATH.resolve()}", file=sys.stderr)

    cfg = configparser.ConfigParser()
    cfg.read(CONFIG_PATH)

    try:
        lat = cfg.getfloat("location", "latitude")
        lon = cfg.getfloat("location", "longitude")
        tz_str = cfg.get("time", "timezone").strip()
    except (configparser.NoSectionError, configparser.NoOptionError) as e:
        print(f"Error reading config file ({CONFIG_PATH}): {e}", file=sys.stderr)
        sys.exit(1)

    return lat, lon, tz_str


# ─────────────────────────────────────────────
#  ECLIPSE REPORT
# ─────────────────────────────────────────────

LUNAR_ECLIPSE_NAMES = {0: "Penumbral", 1: "Partial", 2: "Total"}

def find_eclipses(eph, ts, start_date, observer, tz):
    """
    Scan forward from start_date up to the DE421 ephemeris limit (2053-10-09).
    Returns a dict with keys:
        lunar_partial  — first penumbral or partial lunar eclipse
        lunar_total    — first total lunar eclipse
        solar_partial  — first partial solar eclipse visible at location
        solar_total    — first total/annular solar eclipse visible at location
    Each value is a dict: {date, time_utc, kind} or None if not found.
    """
    earth    = eph["earth"]
    sun_body = eph["sun"]
    moon_body= eph["moon"]

    # Hard ceiling — DE421 ends 2053-10-09. Leave a 10-day safety margin.
    DE421_LIMIT_TT = ts.utc(2053, 10, 1).tt

    t0 = ts.utc(start_date.year, start_date.month, start_date.day)
    t1 = ts.tt_jd(DE421_LIMIT_TT)

    if t0.tt >= t1.tt:
        return {"lunar_partial": None, "lunar_total": None,
                "solar_partial": None, "solar_total": None}

    results = {
        "lunar_partial": None,
        "lunar_total":   None,
        "solar_partial": None,
        "solar_total":   None,
    }

    # ── Lunar eclipses ────────────────────────────────────────────────────
    try:
        ecl_times, ecl_types, _ = lunar_eclipses(t0, t1, eph)
    except Exception:
        ecl_times, ecl_types = [], []
    for t_ecl, etype in zip(ecl_times, ecl_types):
        kind_str = LUNAR_ECLIPSE_NAMES.get(int(etype), "Unknown")
        entry = dict(
            date     = t_ecl.utc_datetime().date(),
            time_utc = t_ecl.utc_datetime(),
            kind     = kind_str,
        )
        if int(etype) == 2 and results["lunar_total"] is None:
            results["lunar_total"] = entry
        elif int(etype) in (0, 1) and results["lunar_partial"] is None:
            results["lunar_partial"] = entry
        if results["lunar_partial"] and results["lunar_total"]:
            break

    # ── Solar eclipses ────────────────────────────────────────────────────
    # Strategy: find every new moon using almanac.moon_phases (accurate to the
    # second), then check topocentric Sun-Moon separation at each one.
    # The old approach used find_discrete with step_days=25, which misses ~96%
    # of new moons (detection window ~1 day, step 25 days → 4% hit rate).
    #
    # Eclipse classification (topocentric separation at closest approach):
    #   < 0.3°  Total or Annular (Moon covers most/all of Sun's disc)
    #   < 1.5°  Partial (Moon partially overlaps Sun's disc as seen from location)
    #   >= 1.5° No eclipse at this location (may be eclipse elsewhere on Earth)
    #
    # We search ±2 days around each new moon for the topocentric minimum.

    def topo_sep_at(t):
        """Topocentric angular separation Sun-Moon at observer location."""
        obs = observer.at(t)
        return obs.observe(moon_body).apparent().separation_from(
               obs.observe(sun_body).apparent()).degrees

    try:
        nm_times, nm_phases = almanac.find_discrete(t0, t1,
            almanac.moon_phases(eph))
    except Exception:
        nm_times, nm_phases = [], []

    for t_nm, phase in zip(nm_times, nm_phases):
        if int(phase) != 0:          # 0 = New Moon in Skyfield moon_phases
            continue
        if t_nm.tt >= DE421_LIMIT_TT:
            break

        # Ternary search for topocentric minimum within ±2 days of new moon
        lo_tt = max(t0.tt, t_nm.tt - 2.0)
        hi_tt = min(DE421_LIMIT_TT, t_nm.tt + 2.0)
        if lo_tt >= hi_tt:
            continue
        try:
            for _ in range(60):
                span = hi_tt - lo_tt
                if span < 1e-6:
                    break
                m1_tt = lo_tt + span / 3
                m2_tt = hi_tt - span / 3
                if topo_sep_at(ts.tt_jd(m1_tt)) > topo_sep_at(ts.tt_jd(m2_tt)):
                    lo_tt = m1_tt
                else:
                    hi_tt = m2_tt
            t_min   = ts.tt_jd((lo_tt + hi_tt) / 2)
            min_sep = topo_sep_at(t_min)
        except Exception:
            continue

        if min_sep >= 1.5:
            continue        # no eclipse at this location

        is_total = min_sep < 0.3
        kind_str = "Total/Annular" if is_total else "Partial"
        entry = dict(
            date     = t_min.utc_datetime().date(),
            time_utc = t_min.utc_datetime(),
            kind     = kind_str,
        )
        if is_total and results["solar_total"] is None:
            results["solar_total"] = entry
        elif not is_total and results["solar_partial"] is None:
            results["solar_partial"] = entry

        if results["solar_partial"] and results["solar_total"]:
            break

    return results


# ─────────────────────────────────────────────
#  BRIGHTEST STARS TABLE  (--brightest)
# ─────────────────────────────────────────────
#
# 100 brightest stars visible from the northern hemisphere with IAU proper names,
# identified by Hipparcos catalog number.  Stars with ecliptic latitude |β| > 10°
# will never have a close planetary conjunction (planets stay within ~7–8° of the
# ecliptic) and are included in the table but show "--------" in aspect columns.
#
# Ecliptic latitudes are approximate J2000 values used only for the |β| > 10° test.
# All position computations use Skyfield at runtime.

BRIGHTEST_STARS = [
    # (name,            HIP,    ecl_lat_deg)   # Bayer / constellation
    ("Sirius",        32349,    -39.6),   # Alpha CMa
    ("Arcturus",      69673,    +30.7),   # Alpha Boo
    ("Vega",          91262,    +61.5),   # Alpha Lyr
    ("Capella",       24608,    +22.9),   # Alpha Aur
    ("Rigel",         24436,    -31.1),   # Beta Ori
    ("Procyon",       37279,    -16.0),   # Alpha CMi
    ("Betelgeuse",    27989,    -16.0),   # Alpha Ori
    ("Altair",        97649,    -29.3),   # Alpha Aql
    ("Aldebaran",     21421,     -5.5),   # Alpha Tau  ← ecliptic
    ("Antares",       80763,     -4.6),   # Alpha Sco  ← ecliptic
    ("Spica",         65474,     -2.1),   # Alpha Vir  ← ecliptic
    ("Pollux",        37826,     +6.7),   # Beta Gem   ← near ecliptic
    ("Fomalhaut",    113368,    -21.1),   # Alpha PsA
    ("Deneb",        102098,    +60.0),   # Alpha Cyg
    ("Regulus",       49669,     +0.5),   # Alpha Leo  ← ecliptic
    ("Castor",        36850,    +10.1),   # Alpha Gem
    ("Bellatrix",     25336,    -24.8),   # Gamma Ori
    ("Elnath",        25428,     -5.4),   # Beta Tau   ← near ecliptic
    ("Alnilam",       26311,    -23.9),   # Epsilon Ori
    ("Alnitak",       26727,    -24.6),   # Zeta Ori
    ("Alioth",        62956,    +56.6),   # Epsilon UMa
    ("Dubhe",         54061,    +51.9),   # Alpha UMa
    ("Mirfak",        15863,    +33.4),   # Alpha Per
    ("Kaus Australis",90185,    -21.0),   # Epsilon Sgr
    ("Alkaid",        67301,    +54.3),   # Eta UMa
    ("Menkalinan",    28360,    +16.8),   # Beta Aur
    ("Alhena",        32246,     -7.2),   # Gamma Gem  ← near ecliptic
    ("Alphard",       46390,    -22.0),   # Alpha Hya
    ("Polaris",       11767,    +66.1),   # Alpha UMi
    ("Hamal",          9884,     +9.6),   # Alpha Ari  ← near ecliptic
    ("Algieba",       50583,    +13.3),   # Gamma Leo
    ("Diphda",         3419,    -20.9),   # Beta Cet
    ("Nunki",         92855,    -26.3),   # Sigma Sgr
    ("Mintaka",       26207,    -23.2),   # Delta Ori
    ("Saiph",         27366,    -24.7),   # Kappa Ori
    ("Alpheratz",       677,    +25.6),   # Alpha And
    ("Kochab",        72607,    +71.9),   # Beta UMi
    ("Rasalhague",    86032,    +36.0),   # Alpha Oph
    ("Algol",         14576,    +22.5),   # Beta Per
    ("Almach",         9640,    +31.0),   # Gamma And
    ("Denebola",      57632,    +12.3),   # Beta Leo
    ("Schedar",        3179,    +46.9),   # Alpha Cas
    ("Izar",          72105,    +44.1),   # Epsilon Boo
    ("Zubenelgenubi", 72622,     +0.7),   # Alpha Lib  ← ecliptic
    ("Aludra",        35904,    -26.0),   # Eta CMa
    ("Enif",         107315,    +30.1),   # Epsilon Peg
    ("Nashira",      107556,     -2.5),   # Gamma Cap  ← ecliptic
    ("Sadalmelik",   109074,    -11.0),   # Alpha Aqr
    ("Markab",       113963,    +14.5),   # Alpha Peg
    ("Sabik",         84012,     -1.5),   # Eta Oph    ← ecliptic
    ("Graffias",      78820,     -1.0),   # Beta Sco   ← ecliptic
    ("Dschubba",      78401,     -1.3),   # Delta Sco  ← ecliptic
    ("Girtab",        87261,    -14.0),   # Kappa Sco
    ("Kaus Media",    89931,    -22.0),   # Delta Sgr
    ("Ascella",       93506,    -25.0),   # Zeta Sgr
    ("Porrima",       61941,     -1.7),   # Gamma Vir  ← ecliptic
    ("Alcyone",       17702,     +4.0),   # Eta Tau (Pleiades) ← near ecliptic
    ("Algorab",       59803,    -12.3),   # Delta Crv
    ("Unukalhai",     80179,    +25.6),   # Alpha Ser
    ("Zubeneschamali",74785,     +8.9),   # Beta Lib   ← near ecliptic
    ("Ain",           20889,     -5.1),   # Epsilon Tau ← near ecliptic
    ("Sadalsuud",    106278,     -9.0),   # Beta Aqr   ← near ecliptic
    ("Gienah",       102488,    +31.0),   # Epsilon Cyg
    ("Matar",        109427,    +20.8),   # Eta Peg
    ("Alphecca",      76267,    +44.7),   # Alpha CrB
    ("Wezen",         34444,    -27.0),   # Delta CMa
    ("Mirzam",        30324,    -27.0),   # Beta CMa
    ("Eltanin",       87833,    +75.0),   # Gamma Dra
    ("Alderamin",    105199,    +77.5),   # Alpha Cep
    ("Sargas",        86228,    -15.5),   # Theta Sco
    ("Mira",          10826,    -14.7),   # Omicron Cet (variable)
    ("Alrakis",       82545,    +55.0),   # Mu Dra
    ("Alphecka",      76267,    +44.7),   # dup Alphecca — skip below
    ("Prima Hyadum",  20205,     -5.0),   # Gamma Tau  ← near ecliptic
    ("Taygeta",       17573,     +4.0),   # 19 Tau (Pleiades)
]

# Deduplicate by HIP number
_seen_hip = set()
_deduped  = []
for _entry in BRIGHTEST_STARS:
    if _entry[1] not in _seen_hip:
        _seen_hip.add(_entry[1])
        _deduped.append(_entry)
BRIGHTEST_STARS = _deduped

# Stars with |ecliptic lat| > this threshold never have planetary conjunctions
BRIGHTEST_ECL_LIMIT = 10.0   # degrees
BRIGHTEST_WARN      = 20.0   # show approaching within this many degrees
BRIGHTEST_ORB       =  6.0   # "in orb" threshold

# Module-level cache: (name → Star object) populated on first call
_BRIGHTEST_STAR_CACHE = None

def get_brightest_stars():
    """
    Load Hipparcos Star objects for all entries in BRIGHTEST_STARS.
    Returns list of (name, ecl_lat, star_obj_or_None).
    star_obj is None if the HIP number is not in the catalog.
    Cached after first call.
    """
    global _BRIGHTEST_STAR_CACHE, _HIP_DF_CACHE
    if _BRIGHTEST_STAR_CACHE is not None:
        return _BRIGHTEST_STAR_CACHE

    # Reuse the Hipparcos dataframe loaded by get_behenian_stars if available
    if _HIP_DF_CACHE is None:
        # Reuse the same loader pattern as get_behenian_stars()
        from skyfield.data import hipparcos
        print("Loading Hipparcos catalog (downloads hip_main.dat on first run, ~37MB)...",
              file=__import__('sys').stderr)
        with load.open(hipparcos.URL) as f:
            _HIP_DF_CACHE = hipparcos.load_dataframe(f)

    result = []
    for name, hip, ecl_lat in BRIGHTEST_STARS:
        try:
            row = _HIP_DF_CACHE.loc[hip]
            star_obj = Star.from_dataframe(row)
        except Exception:
            star_obj = None
        result.append((name, ecl_lat, star_obj))

    _BRIGHTEST_STAR_CACHE = result
    return result


def brightest_aspects(planet_name, ecl_lon, date, tz, eph, ts, observer, topos):
    """
    For each bright star that is near the ecliptic (|β| <= BRIGHTEST_ECL_LIMIT)
    and within BRIGHTEST_WARN degrees of planet_name, return an aspect dict.
    Stars too far from the ecliptic return a stub with can_conjunct=False.
    Only stars the planet is actually approaching are included (moving-away dropped).
    """
    earth   = eph["earth"]
    t_noon  = ts.from_datetime(
        datetime.datetime(date.year, date.month, date.day, 12, 0, 0,
                          tzinfo=datetime.timezone.utc))

    stars   = get_brightest_stars()
    rows    = []
    for star_name, ecl_lat, star_obj in stars:
        can_conjunct = abs(ecl_lat) <= BRIGHTEST_ECL_LIMIT

        if not can_conjunct or star_obj is None:
            # Include as a display stub only — no computation
            rows.append({
                "star":         star_name,
                "can_conjunct": False,
                "separation":   None,
                "within_orb":   False,
                "approach_dt":  None,
            })
            continue

        p_obj    = eph[SKYFIELD_NAMES[planet_name]]
        p_astr   = earth.at(t_noon).observe(p_obj).apparent()
        s_astr   = earth.at(t_noon).observe(star_obj).apparent()
        sep      = p_astr.separation_from(s_astr).degrees

        if sep > BRIGHTEST_WARN:
            continue   # too far away right now — omit entirely

        within_orb  = sep <= BRIGHTEST_ORB
        approach_dt = None
        if not within_orb:
            approach_dt = find_conjunction_time(
                planet_name, star_name, date, eph, ts, observer, topos, tz)
            if approach_dt is None:
                continue   # moving away — drop row

        rows.append({
            "star":         star_name,
            "can_conjunct": True,
            "separation":   round(sep, 2),
            "within_orb":   within_orb,
            "approach_dt":  approach_dt,
        })

    return rows


def _bright_star_sun_sep(star_obj, earth, ts, t_noon, sun_lon):
    """Return ecliptic separation between star and Sun."""
    if star_obj is None:
        return 0.0
    s_lon = behenian_ecl_lon(star_obj, earth, ts, t_noon)
    return ecl_separation(s_lon, sun_lon)


def print_brightest_report(eph, ts, date, lat, lon, tz):
    """
    Print the brightest-stars aspects table.  One row per planet×star pair.
    Stars too far from the ecliptic show '--------' in aspect columns.
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]

    local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
    t_noon     = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))

    sun_lon, _, _ = get_body_position(eph, ts, "Sun", t_noon, observer)
    stars         = get_brightest_stars()

    print()
    print()
    print("=" * 78)
    print(f"  BRIGHTEST STARS  --  {date.strftime('%A, %B %d, %Y')}")
    print("=" * 78)

    # Columns: SIGN = tropical zodiac; CONSTELLATION = true IAU (RA/Dec);
    # CONST SIGN = zodiac sign from ecliptic longitude of constellation
    RW = dict(star=17, sign=12, const=20, constsign=12, planet=8,
              ang=8, lon=8, status=14, approach=16, vis=11)

    def fmt_rrow(star, sign, const, constsign, planet, ang, lon, status, approach, vis):
        return (f"  {star:<{RW['star']}} {sign:<{RW['sign']}} {const:<{RW['const']}}"
                f" {constsign:<{RW['constsign']}}  {planet:<{RW['planet']}}"
                f" {ang:>{RW['ang']}} {lon:>{RW['lon']}}  {status:<{RW['status']}}"
                f" {approach:<{RW['approach']}}  {vis:<{RW['vis']}}")

    rhdr = fmt_rrow('STAR', 'SIGN', 'CONSTELLATION', 'CONST SIGN',
                    'PLANET', 'ANG SEP', 'LON SEP', 'STATUS', 'APPROACH', 'VISIBLE')
    bar  = "-" * len(rhdr)
    print(bar)
    print(rhdr)
    print(bar)

    planets_list = ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]

    for star_name, ecl_lat, star_obj in stars:
        can_conjunct = abs(ecl_lat) <= BRIGHTEST_ECL_LIMIT

        # Night visibility: star > 15° from Sun (longitude-based heliacal rule)
        if star_obj is not None:
            star_sun_sep = _bright_star_sun_sep(star_obj, earth, ts, t_noon, sun_lon)
            vis_str = "night" if star_sun_sep > 15.0 else "solar glare"
        else:
            vis_str = "unknown"

        # ° suffix marks stars close enough to the ecliptic for true planetary conjunction
        display_name = (star_name + " °") if can_conjunct else star_name

        if star_obj is None:
            print(fmt_rrow(display_name, "---", "---", "---", "---", "---", vis_str))
            continue

        # Compute star ecliptic longitude once for this epoch
        star_lon = behenian_ecl_lon(star_obj, earth, ts, t_noon)
        s_astr   = earth.at(t_noon).observe(star_obj).apparent()

        found_any_planet = False
        for planet_name in planets_list:
            ecl_lon, _, _ = get_body_position(eph, ts, planet_name, t_noon, observer)
            p_astr        = earth.at(t_noon).observe(eph[SKYFIELD_NAMES[planet_name]]).apparent()

            ang_sep = p_astr.separation_from(s_astr).degrees          # true on-sky
            lon_sep = ecl_separation(ecl_lon, star_lon)                # longitude only

            # For high-latitude stars (can_conjunct=False), only lon_sep is meaningful.
            # For near-ecliptic stars, use the smaller of the two.
            # Either way, filter on lon_sep — it always reflects longitude alignment.
            if lon_sep > BRIGHTEST_WARN:
                continue

            # within_orb: true conjunction only possible for near-ecliptic stars,
            # but longitude in-orb is shown for all stars.
            if can_conjunct:
                within_orb = min(ang_sep, lon_sep) <= BRIGHTEST_ORB
            else:
                within_orb = lon_sep <= BRIGHTEST_ORB

            approach_dt = None
            if not within_orb:
                approach_dt = find_conjunction_time(
                    planet_name, star_name, date, eph, ts, observer, topos, tz)
                if approach_dt is None:
                    continue   # moving away

            if within_orb:
                status_str   = "IN ORB  <6 deg"
                approach_str = "---"
            else:
                status_str   = "approaching"
                approach_str = approach_dt.strftime("%a %b %d %H:%M")

            # ANG SEP shows "--------" for stars too far from ecliptic for true conjunction
            ang_str = "--------" if not can_conjunct else f"{ang_sep:.1f} deg"
            lon_str = f"{lon_sep:.1f} deg"
            b_sign    = zodiac_sign(star_lon)
            b_const   = star_true_constellation(star_obj, earth, ts, t_noon)
            b_consign, _ = astronomical_constellation(star_lon)
            print(fmt_rrow(display_name, b_sign, b_const, b_consign, planet_name,
                           ang_str, lon_str, status_str, approach_str, vis_str))
            found_any_planet = True

        # If no planet is within BRIGHTEST_WARN longitude of this star, omit the row.
        # A blank "---" row adds no information.

    print(bar)
    print("  °  = star within 10° of ecliptic (planets can pass nearby)")
    print(f"  SIGN       = tropical zodiac sign of star's ecliptic longitude")
    print(f"  CONSTELL.  = true IAU constellation (2D sky boundary, RA/Dec)")
    print(f"  CONST SIGN = zodiac-style sign from ecliptic longitude of constellation")
    print(f"  ANG SEP    = true on-sky angular separation")
    print(f"  LON SEP  = ecliptic longitude separation only (ignores latitude)")
    print(f"  ORB      = within {BRIGHTEST_ORB:.0f} deg by true angular separation (real conjunction)")
    print(f"  LONG ORB = within {BRIGHTEST_ORB:.0f} deg by longitude only (planet on same degree, not physically close)")
    print(f"  VISIBLE  = star > 15 deg from Sun (heliacal rule)")
    print()
    print()
    print("=" * 78)
    print()
    print()


# ─────────────────────────────────────────────
#  BEHENIAN REPORT
# ─────────────────────────────────────────────

def print_behenian_report(eph, ts, date, lat, lon, tz):
    """
    Print a table of Behenian fixed star aspects for the given date.
    Shows any planet within BEHENIAN_ORB (6°) of a star, or approaching
    within BEHENIAN_WARN (20°) with estimated date of closest approach.
    Also indicates whether the star is visible at night on that date.
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
    t_noon     = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))

    # Search a 36-hour window starting at local midnight so that planets
    # which rise during the day and set after midnight (e.g. Jupiter) still
    # have their set time found.  The extra 12 hours beyond local midnight
    # is trimmed to the next-day noon so transits beyond that are ignored.
    local_start = datetime.datetime(date.year, date.month, date.day,  0, 0, 0, tzinfo=tz)
    local_end   = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz) + datetime.timedelta(days=1)
    t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

    # Sun rise/set for night visibility test
    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    sun_rise_times, sun_rise_flags = almanac.find_risings(observer,  sun_body, t0, t1, horizon_degrees=-0.8333)
    sun_set_times,  sun_set_flags  = almanac.find_settings(observer, sun_body, t0, t1, horizon_degrees=-0.8333)
    real_sunrises = [t.utc_datetime() for t, f in zip(sun_rise_times, sun_rise_flags) if f]
    real_sunsets  = [t.utc_datetime() for t, f in zip(sun_set_times,  sun_set_flags)  if f]
    sunrise_utc = real_sunrises[0] if real_sunrises else None
    sunset_utc  = real_sunsets[0]  if real_sunsets  else None

    night_start, night_end = night_window(
        sunrise_utc, sunset_utc, date, tz, ts, observer, sun_body)

    # Pre-compute star rise/set visibility using the star's ecliptic longitude.
    # A star is "visible at night" if the Sun's ecliptic longitude is more than
    # ~15° away from the star (rough heliacal rule), AND the night window exists.
    # More precise: star rises before midnight or is above horizon at some night hour.
    # We use the simple rule: star_lon - sun_lon > 15° and < 345° (not in solar glare).
    sun_lon, _, _ = get_body_position(eph, ts, "Sun", t_noon, observer)

    t_noon_beh = ts.from_datetime(
        datetime.datetime(date.year, date.month, date.day, 12, 0, 0,
                          tzinfo=datetime.timezone.utc))
    earth_beh = eph["earth"]

    def star_night_visible(star_name):
        """True if the star is far enough from the Sun to be visible at night."""
        stars_beh  = get_behenian_stars()
        star_obj   = next((s for n, s in stars_beh if n == star_name), None)
        if star_obj is None:
            return False
        star_lon_v = behenian_ecl_lon(star_obj, earth_beh, ts, t_noon_beh)
        sep        = ecl_separation(star_lon_v, sun_lon)
        return sep > 15.0 and night_start is not None

    # Collect all planet → star relationships
    rows = []
    for name in ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
        ecl_lon, _, _ = get_body_position(eph, ts, name, t_noon, observer)
        retrograde    = is_retrograde(eph, ts, name, t_noon)
        aspects       = behenian_aspects(name, ecl_lon, retrograde, date, tz, eph, ts, observer, topos)
        for asp in aspects:
            rows.append({
                "planet":       name,
                "star":         asp["star"],
                "sep":          asp["separation"],
                "within_orb":   asp["within_orb"],
                "approach_dt":  asp["approach_dt"],
                "night_vis":    star_night_visible(asp["star"]),
            })

    hdr_width = 70
    print()
    print()
    print("=" * hdr_width)
    print(f"  BEHENIAN FIXED STARS  --  {date.strftime('%A, %B %d, %Y')}")
    print("=" * hdr_width)

    if not rows:
        print("  No planets within 20 degrees of a Behenian star today.")
        print()
        print("=" * hdr_width)
        print()
        print()
        return

    # Pre-compute star sign + constellation from ecliptic longitude
    earth_b  = eph["earth"]
    t_noon_b = ts.from_datetime(
        datetime.datetime(date.year, date.month, date.day, 12, 0, 0,
                          tzinfo=datetime.timezone.utc))
    beh_stars_cache = {n: s for n, s in get_behenian_stars()}

    def star_cols(star_name):
        """Return (sign, constellation, constsign) for a star.
        sign        = tropical zodiac sign from ecliptic longitude
        constellation = true IAU constellation (2D RA/Dec boundary)
        constsign   = zodiac sign from ecliptic longitude (same as sign —
                      the ecliptic-longitude-based 'constellation sign')
        """
        star_obj = beh_stars_cache.get(star_name)
        if star_obj is None:
            return "?", "?", "?"
        s_lon   = behenian_ecl_lon(star_obj, earth_b, ts, t_noon_b)
        sign    = zodiac_sign(s_lon)
        const   = star_true_constellation(star_obj, earth_b, ts, t_noon_b)
        consign, _ = astronomical_constellation(s_lon)
        return sign, const, consign

    # Column order matches Brightest table: STAR | SIGN | CONSTELLATION | CONST SIGN | PLANET | SEP | ...
    # sign=12 fits "Sagittarius"; const=20 fits "Triangulum Australe"; constsign=12
    BW = dict(star=15, sign=12, const=20, constsign=12, planet=8, sep=8,
              status=14, approach=16, vis=11)

    def fmt_brow(star, sign, const, constsign, planet, sep, status, approach, vis):
        return (f"  {star:<{BW['star']}} {sign:<{BW['sign']}}"
                f" {const:<{BW['const']}} {constsign:<{BW['constsign']}}"
                f" {planet:<{BW['planet']}} {sep:>{BW['sep']}}"
                f"  {status:<{BW['status']}} {approach:<{BW['approach']}}  {vis:<{BW['vis']}}")

    bhdr = fmt_brow('STAR', 'SIGN', 'CONSTELLATION', 'CONST SIGN',
                    'PLANET', 'SEP', 'STATUS', 'APPROACH', 'VISIBLE')
    bar  = "-" * len(bhdr)
    print(bar)
    print(bhdr)
    print(bar)

    for r in rows:
        sep_str  = f"{r['sep']:.1f} deg"
        if r["within_orb"]:
            status = "IN ORB  <6 deg"
            approach_str = "---"
        else:
            status = "approaching"
            if r["approach_dt"]:
                approach_str = r["approach_dt"].strftime("%a %b %d %H:%M")
            else:
                approach_str = "none in 1 yr"
        vis_str              = "night" if r["night_vis"] else "solar glare"
        sign, const, consign = star_cols(r["star"])
        print(fmt_brow(r["star"] + " °", sign, const, consign, r["planet"],
                       sep_str, status, approach_str, vis_str))

    print(bar)
    print("  °  = star within 10° of ecliptic (planets can pass nearby)")
    print(f"  SIGN       = tropical zodiac sign of star's ecliptic longitude")
    print(f"  CONSTELL.  = true IAU constellation (2D sky boundary, RA/Dec)")
    print(f"  CONST SIGN = zodiac-style sign from ecliptic longitude of constellation")
    print(f"  Orb: within {BEHENIAN_ORB:.0f} deg = active influence  |  Shown: within {BEHENIAN_WARN:.0f} deg")
    print(f"  Approach = Skyfield-computed actual conjunction time (within 366 days)")
    print(f"  Night visible = star >15 deg from Sun (heliacal rule)")
    print()
    print()
    print("=" * hdr_width)
    print()
    print()


def build_behenian_json(eph, ts, date, lat, lon, tz):
    """Return a dict with the same data as print_behenian_report."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
    t_noon     = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))

    # Search a 36-hour window starting at local midnight so that planets
    # which rise during the day and set after midnight (e.g. Jupiter) still
    # have their set time found.  The extra 12 hours beyond local midnight
    # is trimmed to the next-day noon so transits beyond that are ignored.
    local_start = datetime.datetime(date.year, date.month, date.day,  0, 0, 0, tzinfo=tz)
    local_end   = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz) + datetime.timedelta(days=1)
    t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    sun_rise_times, sun_rise_flags = almanac.find_risings(observer,  sun_body, t0, t1, horizon_degrees=-0.8333)
    sun_set_times,  sun_set_flags  = almanac.find_settings(observer, sun_body, t0, t1, horizon_degrees=-0.8333)
    real_sunrises = [t.utc_datetime() for t, f in zip(sun_rise_times, sun_rise_flags) if f]
    real_sunsets  = [t.utc_datetime() for t, f in zip(sun_set_times,  sun_set_flags)  if f]
    sunrise_utc = real_sunrises[0] if real_sunrises else None
    sunset_utc  = real_sunsets[0]  if real_sunsets  else None
    night_start, night_end = night_window(
        sunrise_utc, sunset_utc, date, tz, ts, observer, sun_body)

    sun_lon, _, _ = get_body_position(eph, ts, "Sun", t_noon, observer)

    t_noon_beh = ts.from_datetime(
        datetime.datetime(date.year, date.month, date.day, 12, 0, 0,
                          tzinfo=datetime.timezone.utc))
    earth_beh = eph["earth"]

    def star_night_visible(star_name):
        stars_beh  = get_behenian_stars()
        star_obj   = next((s for n, s in stars_beh if n == star_name), None)
        if star_obj is None:
            return False
        star_lon_v = behenian_ecl_lon(star_obj, earth_beh, ts, t_noon_beh)
        sep        = ecl_separation(star_lon_v, sun_lon)
        return sep > 15.0 and night_start is not None

    aspects_out = []
    for name in ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
        ecl_lon, _, _ = get_body_position(eph, ts, name, t_noon, observer)
        retrograde    = is_retrograde(eph, ts, name, t_noon)
        aspects       = behenian_aspects(name, ecl_lon, retrograde, date, tz, eph, ts, observer, topos)
        for asp in aspects:
            aspects_out.append({
                "planet":        name,
                "star":          asp["star"],
                "separation_deg": asp["separation"],
                "within_orb":    asp["within_orb"],
                "approach_local": _fmt_local(asp["approach_dt"], tz) if asp["approach_dt"] else None,
                "night_visible": star_night_visible(asp["star"]),
            })

    return {
        "date":     date.isoformat(),
        "location": {"lat": lat, "lon": lon, "timezone": tz.key},
        "aspects":  aspects_out,
    }



# ─────────────────────────────────────────────
#  BEHENIAN NIGHT PEAK TABLE
# ─────────────────────────────────────────────

def find_star_night_peak(star_obj, observer, ts, night_start_utc, night_end_utc):
    """
    Find the time of highest altitude for a fixed star during a single night window.
    Returns (peak_tt_jd, peak_alt_deg) or (None, None) if below horizon all night.
    """
    if night_start_utc is None or night_end_utc is None:
        return None, None

    t_start = ts.from_datetime(night_start_utc.replace(tzinfo=datetime.timezone.utc))
    t_end   = ts.from_datetime(night_end_utc.replace(tzinfo=datetime.timezone.utc))
    duration_days = (night_end_utc - night_start_utc).total_seconds() / 86400.0
    n_steps   = max(2, int(duration_days * 48))  # ~30-min steps
    step_size = duration_days / n_steps

    best_alt = -90.0
    best_tt  = None
    for step in range(n_steps + 1):
        tt = t_start.tt + step * step_size
        alt = star_alt_at(star_obj, observer, ts, tt)
        if alt > best_alt:
            best_alt = alt
            best_tt  = tt

    if best_tt is None or best_alt <= 0:
        return None, None

    # Ternary refine ±1 hour
    lo = max(best_tt - 1/24, t_start.tt)
    hi = min(best_tt + 1/24, t_end.tt)
    for _ in range(40):
        span = hi - lo
        if span < 1e-7:
            break
        m1 = lo + span / 3
        m2 = hi - span / 3
        if star_alt_at(star_obj, observer, ts, m1) < star_alt_at(star_obj, observer, ts, m2):
            lo = m1
        else:
            hi = m2
    peak_tt = (lo + hi) / 2
    peak_alt = star_alt_at(star_obj, observer, ts, peak_tt)
    return peak_tt, peak_alt


def find_star_transit(star_obj, observer, ts, t0, t1):
    """
    Find the transit (upper culmination) of a fixed star within [t0, t1].
    Returns (peak_tt_jd, peak_alt_deg) or (None, None) if below horizon all day.
    Uses almanac.find_transits for accuracy, falls back to sampling if needed.
    """
    try:
        trans_times = almanac.find_transits(observer, star_obj, t0, t1)
        if len(trans_times) > 0:
            t = trans_times[0]
            alt, _, _ = observer.at(t).observe(star_obj).apparent().altaz()
            if alt.degrees > 0:
                return t.tt, alt.degrees
    except Exception:
        pass
    # Fallback: sample every 30 min
    duration_days = (t1.tt - t0.tt)
    n_steps = max(2, int(duration_days * 48))
    step = duration_days / n_steps
    best_alt, best_tt = -90.0, None
    for i in range(n_steps + 1):
        tt = t0.tt + i * step
        alt = star_alt_at(star_obj, observer, ts, tt)
        if alt > best_alt:
            best_alt, best_tt = alt, tt
    if best_tt is None or best_alt <= 0:
        return None, None
    # Refine
    lo = max(best_tt - 1/24, t0.tt)
    hi = min(best_tt + 1/24, t1.tt)
    for _ in range(40):
        span = hi - lo
        if span < 1e-7:
            break
        m1, m2 = lo + span/3, hi - span/3
        if star_alt_at(star_obj, observer, ts, m1) < star_alt_at(star_obj, observer, ts, m2):
            lo = m1
        else:
            hi = m2
    peak_tt = (lo + hi) / 2
    return peak_tt, star_alt_at(star_obj, observer, ts, peak_tt)



def _get_night_window_for_day(d, observer, sun_body, ts, tz):
    """Return (night_start_utc, night_end_utc) for calendar day d."""
    local_start = datetime.datetime(d.year, d.month, d.day, 0, 0, 0, tzinfo=tz)
    local_end   = datetime.datetime(d.year, d.month, d.day, 23, 59, 59, tzinfo=tz)
    t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))
    ss_times, ss_flags = almanac.find_settings(observer, sun_body, t0, t1,
                                                horizon_degrees=-0.8333)
    real_ss    = [t.utc_datetime() for t, f in zip(ss_times, ss_flags) if f]
    sunset_utc = real_ss[0] if real_ss else None
    sr_times, sr_flags = almanac.find_risings(observer, sun_body, t0, t1,
                                               horizon_degrees=-0.8333)
    real_sr     = [t.utc_datetime() for t, f in zip(sr_times, sr_flags) if f]
    sunrise_utc = real_sr[0] if real_sr else None
    ns, ne = night_window(sunrise_utc, sunset_utc, d, tz, ts, observer, sun_body)
    return ns, ne


def _utc_in_night(utc_dt, night_start_utc, night_end_utc):
    """Return True if utc_dt falls within [night_start_utc, night_end_utc]."""
    if night_start_utc is None or night_end_utc is None or utc_dt is None:
        return False
    def _tz(dt):
        return dt if dt.tzinfo else dt.replace(tzinfo=datetime.timezone.utc)
    return _tz(night_start_utc) <= _tz(utc_dt) <= _tz(night_end_utc)


def find_next_star_night_peak(star_obj, observer, sun_body, earth, topos, ts, tz,
                               start_date, max_days=366):
    """
    Scan forward from start_date for the next night the star is visible,
    returning its peak during that night window and whether it is a transit.
      is_transit=True  → meridian crossing falls in the night window
      is_transit=False → highest sample during darkness (transit is in daytime)
    Returns dict(date, peak_utc, is_transit) or None.
    """
    for offset in range(max_days):
        d  = start_date + datetime.timedelta(days=offset)
        ns, ne = _get_night_window_for_day(d, observer, sun_body, ts, tz)
        if ns is None:
            continue

        t_ns = ts.from_datetime(ns.replace(tzinfo=datetime.timezone.utc))
        t_ne = ts.from_datetime(ne.replace(tzinfo=datetime.timezone.utc))

        # Transit inside night window?
        try:
            trans = almanac.find_transits(observer, star_obj, t_ns, t_ne)
        except Exception:
            trans = []
        if len(trans) > 0:
            alt, _, _ = observer.at(trans[0]).observe(star_obj).apparent().altaz()
            if alt.degrees > 0:
                return {"date": d, "peak_utc": trans[0].utc_datetime(),
                        "is_transit": True}

        # No night transit — sample for highest point
        peak_tt, _ = find_star_night_peak(star_obj, observer, ts, ns, ne)
        if peak_tt is not None:
            return {"date": d, "peak_utc": ts.tt_jd(peak_tt).utc_datetime(),
                    "is_transit": False}

    return None


def find_next_star_night_transit(star_obj, observer, sun_body, ts, tz,
                                  start_date, max_days=730):
    """
    Scan forward up to max_days for the next night on which the star's
    meridian transit falls within the night window.
    Returns (date, transit_utc) or (None, None).
    """
    for offset in range(max_days):
        d  = start_date + datetime.timedelta(days=offset)
        ns, ne = _get_night_window_for_day(d, observer, sun_body, ts, tz)
        if ns is None:
            continue
        t_ns = ts.from_datetime(ns.replace(tzinfo=datetime.timezone.utc))
        t_ne = ts.from_datetime(ne.replace(tzinfo=datetime.timezone.utc))
        try:
            trans = almanac.find_transits(observer, star_obj, t_ns, t_ne)
        except Exception:
            continue
        if len(trans) > 0:
            alt, _, _ = observer.at(trans[0]).observe(star_obj).apparent().altaz()
            if alt.degrees > 0:
                return d, trans[0].utc_datetime()
    return None, None


def print_behenian_night_report(eph, ts, start_date, lat, lon, tz):
    """
    For each Behenian star:
      DATE/TIME/TYPE     = next night peak (transit if meridian crossing is
                           during darkness, night peak if it's in daytime)
      NEXT NIGHT TRANSIT = next date+time the star transits at night
      CONJ               = any planet within 6 deg at the peak moment
    Activated when both --behenian and --nighttransit are passed.
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]
    sun_body = eph[SKYFIELD_NAMES["Sun"]]

    stars = get_behenian_stars()

    # Column widths
    SNW = dict(star=13, date=12, time=5, type_=10, nxtdate=12, nxttime=5)

    def fmt_srow(star, date, time, type_, nxtdate, nxttime, conj=''):
        base = (f"  {star:<{SNW['star']}} {date:<{SNW['date']}} {time:>{SNW['time']}}"
                f"  {type_:<{SNW['type_']}} {nxtdate:<{SNW['nxtdate']}} {nxttime:>{SNW['nxttime']}}")
        return base + (f"  {conj}" if conj else "")

    hdr_line = (f"  {'STAR':<{SNW['star']}} {'DATE':<{SNW['date']}} {'TIME':>{SNW['time']}}"
                f"  {'TYPE':<{SNW['type_']}} {'NEXT NIGHT TRANSIT':<{SNW['nxtdate']+1+SNW['nxttime']}}")
    width = len(hdr_line)
    bar   = "-" * width

    print()
    print()
    print("=" * 70)
    print(f"  BEHENIAN STARS — NEXT NIGHT PEAK  (scanning up to 366 days from {start_date})")
    print("=" * 70)
    print(hdr_line)
    print(bar)

    for star_name, star_obj in stars:
        result = find_next_star_night_peak(
            star_obj, observer, sun_body, earth, topos, ts, tz, start_date)

        if result is None:
            print(f"  {star_name:<{SNW['star']}} no night visibility in 366 days")
            continue

        peak_utc   = result["peak_utc"]
        is_transit = result["is_transit"]
        d          = result["date"]
        date_str   = d.strftime("%a %b %d")
        time_str   = peak_utc.astimezone(tz).strftime("%H:%M")
        type_str   = "transit   " if is_transit else "night peak"

        # Next nighttime transit
        nxt_d, nxt_utc = find_next_star_night_transit(
            star_obj, observer, sun_body, ts, tz, start_date)
        nxtdate_str = nxt_d.strftime("%a %b %d") if nxt_d else "none in 2yr"
        nxttime_str = nxt_utc.astimezone(tz).strftime("%H:%M") if nxt_utc else ""

        # Planet conjunctions at peak moment
        peak_t   = ts.from_datetime(peak_utc.replace(tzinfo=datetime.timezone.utc))
        star_lon = behenian_ecl_lon(star_obj, earth, ts, peak_t)
        conj_parts = []
        for pname in ["Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
            p_obj  = eph[SKYFIELD_NAMES[pname]]
            p_astr = (earth + topos).at(peak_t).observe(p_obj).apparent()
            _, p_lon_obj, _ = p_astr.frame_latlon(ecliptic_frame)
            sep = ecl_separation(p_lon_obj.degrees % 360.0, star_lon)
            if sep <= BEHENIAN_ORB:
                conj_parts.append(f"{pname} {sep:.1f}d")
        conj_str = "conj: " + ", ".join(conj_parts) if conj_parts else ""

        print(fmt_srow(star_name, date_str, time_str, type_str,
                       nxtdate_str, nxttime_str, conj_str))

    print(bar)
    print(f"  transit    = meridian crossing falls within night window")
    print(f"  night peak = highest point during darkness (transit is in daytime)")
    print(f"  NEXT NIGHT TRANSIT = next date the star transits after dark")
    print(f"  conj = planet within {BEHENIAN_ORB:.0f} deg of star at peak time")
    print()
    print()
    print("=" * 70)
    print()
    print()


def build_behenian_night_json(eph, ts, start_date, lat, lon, tz):
    """Return a dict with the same data as print_behenian_night_report."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]
    sun_body = eph[SKYFIELD_NAMES["Sun"]]

    stars = get_behenian_stars()
    rows  = []

    for star_name, star_obj in stars:
        result = find_next_star_night_peak(
            star_obj, observer, sun_body, earth, topos, ts, tz, start_date)

        nxt_d, nxt_utc = find_next_star_night_transit(
            star_obj, observer, sun_body, ts, tz, start_date)

        if result is None:
            rows.append({
                "star": star_name,
                "date": None, "peak_local": None, "type": None,
                "next_night_transit": None,
                "conjunctions": [],
            })
            continue

        peak_utc   = result["peak_utc"]
        is_transit = result["is_transit"]
        d          = result["date"]
        peak_t     = ts.from_datetime(peak_utc.replace(tzinfo=datetime.timezone.utc))
        star_lon   = behenian_ecl_lon(star_obj, earth, ts, peak_t)

        conjunctions = []
        for pname in ["Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
            p_obj  = eph[SKYFIELD_NAMES[pname]]
            p_astr = (earth + topos).at(peak_t).observe(p_obj).apparent()
            _, p_lon_obj, _ = p_astr.frame_latlon(ecliptic_frame)
            sep = ecl_separation(p_lon_obj.degrees % 360.0, star_lon)
            if sep <= BEHENIAN_ORB:
                conjunctions.append({"planet": pname, "separation_deg": round(sep, 2)})

        rows.append({
            "star":               star_name,
            "date":               d.isoformat(),
            "peak_local":         _fmt_local(peak_utc, tz),
            "type":               "transit" if is_transit else "night peak",
            "next_night_transit": _fmt_local(nxt_utc, tz) if nxt_utc else None,
            "conjunctions":       conjunctions,
        })

    return {
        "start_date": start_date.isoformat(),
        "location":   {"lat": lat, "lon": lon, "timezone": tz.key},
        "stars":      rows,
    }


# ─────────────────────────────────────────────
#  EQUINOX / SOLSTICE REPORT
# ─────────────────────────────────────────────

def find_next_seasons(eph, ts, start_date, max_years=3):
    """
    Return a list of the next occurrence of each of the four solar turning
    points, scanning up to max_years ahead from start_date.

    Returns a list of dicts sorted by date:
        {name, t, date_utc}
    where name is one of:
        "Spring Equinox", "Summer Solstice", "Autumnal Equinox", "Winter Solstice"
    and t is a Skyfield Time object at the exact moment.

    Skyfield's seasons() function returns the four events in one year.
    We scan multiple years to find the NEXT occurrence of each.
    """
    # Skyfield season indices: 0=Spring Equinox, 1=Summer Solstice,
    #                          2=Autumnal Equinox, 3=Winter Solstice
    SEASON_NAMES = {
        0: "Spring Equinox",
        1: "Summer Solstice",
        2: "Autumnal Equinox",
        3: "Winter Solstice",
    }

    t0 = ts.utc(start_date.year, start_date.month, start_date.day)
    t1 = ts.utc(start_date.year + max_years, start_date.month, start_date.day)

    try:
        season_times, season_idxs = almanac.find_discrete(t0, t1,
            almanac.seasons(eph))
    except Exception:
        return []

    results = {}
    for t, idx in zip(season_times, season_idxs):
        key = int(idx)
        if key not in results:
            results[key] = {
                "name":     SEASON_NAMES[key],
                "t":        t,
                "date_utc": t.utc_datetime(),
            }
        if len(results) == 4:
            break

    return sorted(results.values(), key=lambda r: r["date_utc"])


def print_equinox_report(eph, ts, start_date, lat, lon, tz):
    """
    Print a table of the next spring equinox, summer solstice, autumnal equinox,
    and winter solstice, showing:
      - Local date and time of the event
      - Local time of solar noon (Sun at highest point) on that day
      - Moon phase name and illumination % on that day
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]

    seasons  = find_next_seasons(eph, ts, start_date)

    width = 70
    bar   = "-" * width

    # Column widths
    EW = dict(name=18, date=16, time=5, noon=5, phase=18, illum=5)

    def fmt_erow(name, date, time, noon, phase, illum):
        return (f"  {name:<{EW['name']}} {date:<{EW['date']}} {time:>{EW['time']}}"
                f"  {noon:>{EW['noon']}}  {phase:<{EW['phase']}} {illum:>{EW['illum']}}")

    hdr = fmt_erow("EVENT", "DATE", "TIME", "NOON", "MOON PHASE", "ILLUM")

    print()
    print()
    print("=" * width)
    print(f"  EQUINOXES & SOLSTICES  (next occurrence from {start_date})")
    print("=" * width)
    print(hdr)
    print(bar)

    for s in seasons:
        local_dt  = s["date_utc"].astimezone(tz)
        date_str  = local_dt.strftime("%a %b %d, %Y")
        time_str  = local_dt.strftime("%H:%M")
        d         = local_dt.date()

        # Solar noon: find upper meridian transit of the Sun on this date
        local_start = datetime.datetime(d.year, d.month, d.day,  0, 0, 0, tzinfo=tz)
        local_end   = datetime.datetime(d.year, d.month, d.day, 23,59,59, tzinfo=tz)
        t0_day = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
        t1_day = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))
        sun_body = eph[SKYFIELD_NAMES["Sun"]]
        try:
            f_mer = almanac.meridian_transits(eph, sun_body, topos)
            tt, te = almanac.find_discrete(t0_day, t1_day, f_mer)
            noon_utc = next((t.utc_datetime() for t, e in zip(tt, te) if int(e) == 1), None)
        except Exception:
            noon_utc = None
        noon_str = noon_utc.astimezone(tz).strftime("%H:%M") if noon_utc else "  ---"

        # Moon phase on this day (at local noon)
        local_noon = datetime.datetime(d.year, d.month, d.day, 12, 0, 0, tzinfo=tz)
        t_noon = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))
        phase_name, illum_pct = get_moon_phase(eph, ts, t_noon)
        illum_str = f"{illum_pct}%"

        print(fmt_erow(s["name"], date_str, time_str, noon_str, phase_name, illum_str))

    print(bar)
    print("  TIME  = local time the Sun reaches exact equinox/solstice point")
    print("  NOON  = local solar noon (Sun at highest altitude) on that day")
    print("  ILLUM = Moon illumination % at local noon")
    print()
    print()
    print("=" * width)
    print()
    print()


def build_equinox_json(eph, ts, start_date, lat, lon, tz):
    """Return equinox/solstice data as a list for --json output."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    seasons = find_next_seasons(eph, ts, start_date)
    rows    = []

    for s in seasons:
        local_dt = s["date_utc"].astimezone(tz)
        d        = local_dt.date()

        local_start = datetime.datetime(d.year, d.month, d.day,  0, 0, 0, tzinfo=tz)
        local_end   = datetime.datetime(d.year, d.month, d.day, 23,59,59, tzinfo=tz)
        t0_day = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
        t1_day = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))
        sun_body = eph[SKYFIELD_NAMES["Sun"]]
        try:
            f_mer = almanac.meridian_transits(eph, sun_body, topos)
            tt, te = almanac.find_discrete(t0_day, t1_day, f_mer)
            noon_utc = next((t.utc_datetime() for t, e in zip(tt, te) if int(e) == 1), None)
        except Exception:
            noon_utc = None

        local_noon = datetime.datetime(d.year, d.month, d.day, 12, 0, 0, tzinfo=tz)
        t_noon = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))
        phase_name, illum_pct = get_moon_phase(eph, ts, t_noon)

        rows.append({
            "event":        s["name"],
            "date":         d.isoformat(),
            "time_local":   _fmt_local(s["date_utc"], tz),
            "solar_noon":   _fmt_local(noon_utc, tz) if noon_utc else None,
            "moon_phase":   phase_name,
            "moon_illum":   illum_pct,
        })

    return rows


# ─────────────────────────────────────────────
#  RISINGS TABLE  (--risings)
# ─────────────────────────────────────────────

def _star_rise_transit_set(star_obj, star_name, observer, earth, ts, tz, date):
    """
    Compute rise, upper transit, antitransit (lower transit), and set for a
    fixed star on `date`.  Returns dict with keys:
      rise, transit, antitransit, set_, status, alt
    All datetimes are UTC; status: 'normal', 'circumpolar', or 'never'.

    Transit search uses a 36h window (midnight → next-day noon).
    Rise/set search uses a 48h window (prev-day noon → next-day noon) to
    capture rises that occurred before local midnight (e.g. a star rising at
    22:00 yesterday that transits at 02:00 today).
    Arc-pairing selects the last rise before the transit and first set after.
    """
    horizon_deg = -0.5667   # standard for point sources

    # Transit search: today midnight → next-day noon (36h forward)
    # Rise/set search: previous-day noon → next-day noon (48h total)
    # The wider rise/set window ensures we catch rises that happened before
    # midnight (e.g. a star that rose at 22:00 yesterday and transits at 02:00
    # today — the rise would be missed by a midnight-start window).
    local_start     = datetime.datetime(date.year, date.month, date.day,  0, 0, 0, tzinfo=tz)
    local_start_ext = local_start - datetime.timedelta(hours=12)   # prev-day noon
    local_end36     = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)                       + datetime.timedelta(days=1)
    t0      = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t0_ext  = ts.from_datetime(local_start_ext.astimezone(datetime.timezone.utc))
    t1_36   = ts.from_datetime(local_end36.astimezone(datetime.timezone.utc))

    # Upper transit via find_transits (Skyfield's recommended approach for stars)
    transit_utc     = None
    antitransit_utc = None
    # Primary: find_transits gives upper culmination directly
    try:
        trans_times = almanac.find_transits(observer, star_obj, t0, t1_36)
        if len(trans_times) > 0:
            t_up = trans_times[0]
            alt_up, _, _ = observer.at(t_up).observe(star_obj).apparent().altaz()
            if alt_up.degrees > -90:
                transit_utc = t_up.utc_datetime()
    except Exception:
        pass

    if transit_utc is None:
        # Fallback: sample every 30 min
        t1_24 = ts.from_datetime(
            datetime.datetime(date.year, date.month, date.day, 23, 59, 59, tzinfo=tz)
            .astimezone(datetime.timezone.utc))
        transit_tt, _ = find_star_transit(star_obj, observer, ts, t0, t1_24)
        transit_utc = ts.tt_jd(transit_tt).utc_datetime() if transit_tt else None

    # Antitransit: lower culmination ≈ upper transit + half sidereal day (11h58m02s)
    # Find it by scanning ±2h around that estimate using find_transits on a shifted window
    if transit_utc is not None:
        HALF_SIDEREAL = datetime.timedelta(hours=11, minutes=58, seconds=2)
        anti_estimate = transit_utc + HALF_SIDEREAL
        anti_t0 = ts.from_datetime(
            (anti_estimate - datetime.timedelta(hours=2))
            .replace(tzinfo=datetime.timezone.utc))
        anti_t1 = ts.from_datetime(
            (anti_estimate + datetime.timedelta(hours=2))
            .replace(tzinfo=datetime.timezone.utc))
        try:
            # find_transits returns upper transits; lower = minimum altitude crossing
            # Use almanac.find_discrete with meridian_transits to get lower (event=0)
            # Build a temporary single-body ephemeris position approach:
            # Simplest reliable method: sample altitude in ±2h window, find minimum
            n = 48  # 5-min steps over 4 hours
            step = (anti_t1.tt - anti_t0.tt) / n
            best_alt = 999.0
            best_tt  = None
            for i in range(n + 1):
                tt = anti_t0.tt + i * step
                t_s = ts.tt_jd(tt)
                alt, _, _ = observer.at(t_s).observe(star_obj).apparent().altaz()
                if alt.degrees < best_alt:
                    best_alt = alt.degrees
                    best_tt  = tt
            # Ternary refine for minimum
            lo, hi = max(anti_t0.tt, best_tt - step), min(anti_t1.tt, best_tt + step)
            for _ in range(40):
                span = hi - lo
                if span < 1e-6:
                    break
                m1, m2 = lo + span/3, hi - span/3
                a1 = observer.at(ts.tt_jd(m1)).observe(star_obj).apparent().altaz()[0].degrees
                a2 = observer.at(ts.tt_jd(m2)).observe(star_obj).apparent().altaz()[0].degrees
                if a1 < a2:
                    hi = m2
                else:
                    lo = m1
            antitransit_utc = ts.tt_jd((lo + hi) / 2).utc_datetime()
        except Exception:
            antitransit_utc = None

    # Rise and set: search the full 48h window (prev-day noon → next-day noon)
    # so rises that occurred before local midnight are captured.
    try:
        rt, rf = almanac.find_risings( observer, star_obj, t0_ext, t1_36,
                                       horizon_degrees=horizon_deg)
        st, sf = almanac.find_settings(observer, star_obj, t0_ext, t1_36,
                                       horizon_degrees=horizon_deg)
    except Exception:
        rt, rf, st, sf = [], [], [], []

    real_rises = [t.utc_datetime() for t, f in zip(rt, rf) if f]
    real_sets  = [t.utc_datetime() for t, f in zip(st, sf) if f]

    # Arc-pair rise/set around upper transit
    if transit_utc:
        rises_before = [r for r in real_rises if r <= transit_utc]
        sets_after   = [s for s in real_sets  if s >  transit_utc]
        rise_utc = rises_before[-1] if rises_before else None
        set_utc  = sets_after[0]    if sets_after   else None
    else:
        rise_utc = real_rises[0] if real_rises else None
        set_utc  = real_sets[0]  if real_sets  else None

    # Circumpolar / never-rises
    if rise_utc is None and set_utc is None:
        t_noon = ts.from_datetime(
            datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
            .astimezone(datetime.timezone.utc))
        alt, _, _ = observer.at(t_noon).observe(star_obj).apparent().altaz()
        status = "circumpolar" if alt.degrees > horizon_deg else "never"
    else:
        status = "normal"

    return {
        "rise":        rise_utc,
        "transit":     transit_utc,
        "antitransit": antitransit_utc,
        "set_":        set_utc,
        "status":      status,
    }


import math as _math

def _ecl_lon_to_star(ecl_lon_deg):
    """
    Return a Skyfield Star at ecliptic latitude 0, ecliptic longitude ecl_lon_deg.
    Converts to J2000 RA/Dec using mean obliquity 23.43929111 deg.
    """
    lon_r = _math.radians(ecl_lon_deg % 360.0)
    eps   = _math.radians(23.43929111)
    x_eq  =  _math.cos(lon_r)
    y_eq  =  _math.sin(lon_r) * _math.cos(eps)
    z_eq  =  _math.sin(lon_r) * _math.sin(eps)
    ra_rad  = _math.atan2(y_eq, x_eq) % (2 * _math.pi)
    dec_rad = _math.asin(max(-1.0, min(1.0, z_eq)))
    return Star(ra_hours=_math.degrees(ra_rad) / 15.0,
                dec_degrees=_math.degrees(dec_rad))


def _compute_events(star, observer, earth, ts, tz, date):
    """
    Compute rise, transit, antitransit, set for a Star object on `date`.
    Returns dict: rise, transit, antitransit, set_, status  (UTC datetimes).
    Uses 48h rise/set window (prev noon to next noon) and 36h transit window.
    """
    horizon_deg = -0.5667
    UTC = datetime.timezone.utc

    local_start     = datetime.datetime(date.year, date.month, date.day, 0, 0, 0, tzinfo=tz)
    local_start_ext = local_start - datetime.timedelta(hours=12)
    local_end36     = local_start + datetime.timedelta(hours=36)
    local_end24     = local_start + datetime.timedelta(hours=24) - datetime.timedelta(seconds=1)

    t0     = ts.from_datetime(local_start.astimezone(UTC))
    t0_ext = ts.from_datetime(local_start_ext.astimezone(UTC))
    t1_36  = ts.from_datetime(local_end36.astimezone(UTC))
    t1_24  = ts.from_datetime(local_end24.astimezone(UTC))

    # Upper transit
    transit_utc = None
    try:
        trans = almanac.find_transits(observer, star, t0, t1_36)
        if len(trans) > 0:
            transit_utc = trans[0].utc_datetime()
    except Exception:
        pass
    if transit_utc is None:
        transit_tt, _ = find_star_transit(star, observer, ts, t0, t1_24)
        if transit_tt:
            transit_utc = ts.tt_jd(transit_tt).utc_datetime()

    # Antitransit: minimum altitude ~11h58m02s after upper transit
    antitransit_utc = None
    if transit_utc is not None:
        est = transit_utc + datetime.timedelta(hours=11, minutes=58, seconds=2)
        at0 = ts.from_datetime((est - datetime.timedelta(hours=2)).replace(tzinfo=UTC))
        at1 = ts.from_datetime((est + datetime.timedelta(hours=2)).replace(tzinfo=UTC))
        try:
            n    = 48
            step = (at1.tt - at0.tt) / n
            best_alt, best_tt = 999.0, None
            for i in range(n + 1):
                tt  = at0.tt + i * step
                alt = observer.at(ts.tt_jd(tt)).observe(star).apparent().altaz()[0].degrees
                if alt < best_alt:
                    best_alt, best_tt = alt, tt
            lo = max(at0.tt, best_tt - step)
            hi = min(at1.tt, best_tt + step)
            for _ in range(40):
                span = hi - lo
                if span < 1e-6: break
                m1, m2 = lo + span/3, hi - span/3
                a1 = observer.at(ts.tt_jd(m1)).observe(star).apparent().altaz()[0].degrees
                a2 = observer.at(ts.tt_jd(m2)).observe(star).apparent().altaz()[0].degrees
                if a1 < a2: hi = m2
                else:       lo = m1
            antitransit_utc = ts.tt_jd((lo + hi) / 2).utc_datetime()
        except Exception:
            pass

    # Rise and set (48h window)
    try:
        rt, rf = almanac.find_risings( observer, star, t0_ext, t1_36,
                                       horizon_degrees=horizon_deg)
        st, sf = almanac.find_settings(observer, star, t0_ext, t1_36,
                                       horizon_degrees=horizon_deg)
    except Exception:
        rt, rf, st, sf = [], [], [], []

    real_rises = [t.utc_datetime() for t, f in zip(rt, rf) if f]
    real_sets  = [t.utc_datetime() for t, f in zip(st, sf) if f]

    if transit_utc:
        rises_before = [r for r in real_rises if r <= transit_utc]
        sets_after   = [s for s in real_sets  if s >  transit_utc]
        rise_utc = rises_before[-1] if rises_before else None
        set_utc  = sets_after[0]    if sets_after   else None
    else:
        rise_utc = real_rises[0] if real_rises else None
        set_utc  = real_sets[0]  if real_sets  else None

    if rise_utc is None and set_utc is None:
        t_noon = ts.from_datetime(
            datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
            .astimezone(UTC))
        alt = observer.at(t_noon).observe(star).apparent().altaz()[0].degrees
        status = "circumpolar" if alt > horizon_deg else "never"
    else:
        status = "normal"

    return {"rise": rise_utc, "transit": transit_utc,
            "antitransit": antitransit_utc, "set_": set_utc, "status": status}


def _print_risings_table(title, rows, date, tz, night_start, night_end, sun_up_at, extra_footer=()):
    """Shared printer for all risings tables."""
    UTC = datetime.timezone.utc

    def ttag(dt):
        if dt is None: return "   "
        return "[D]" if sun_up_at(dt) else "[N]"

    def u(dt):
        if dt is None: return None
        return dt if dt.tzinfo else dt.replace(tzinfo=UTC)

    RW = dict(body=18, rise=5, transit=9, set_=6, anti=9, nvis=5, end=5)

    def fmt_row(body, rise, transit, set_, anti, nvis, end, note=""):
        return (f"  {body:<{RW['body']}} {rise:>{RW['rise']}}"
                f" {transit:>{RW['transit']}} {set_:>{RW['set_']}}"
                f" {anti:>{RW['anti']}}  {nvis:>{RW['nvis']}}  {end:>{RW['end']}}"
                + (f"  {note}" if note else ""))

    hdr = fmt_row("BODY", "RISE", "TRANSIT", "SET", "ANTITRANS", "NVIS", "END")
    bar = "-" * len(hdr)
    w   = len(bar)

    print()
    print()
    print("=" * w)
    print(f"  {title}  --  {date.strftime('%A, %B %d, %Y')}")
    print("=" * w)
    print(hdr)
    print(bar)

    ns = u(night_start)
    ne = u(night_end)

    for r in rows:
        if r["status"] == "circumpolar":
            rise_str = set_str = " ----"
            transit_str = f"{ttag(r['transit'])}{fmt_time(r['transit'], tz)}"                           if r["transit"] else "  ----   "
            anti_str    = f"{ttag(r.get('antitransit'))}{fmt_time(r.get('antitransit'), tz)}"                           if r.get("antitransit") else "  ----  "
            nvis_str = end_str = " ----"
            note = "(*) circumpolar"
        elif r["status"] == "never":
            rise_str = " ----"; set_str = " -----"
            transit_str = "  ----   "; anti_str = "  ----  "
            nvis_str = end_str = " ----"
            note = "(-) never rises"
        else:
            rise_str    = fmt_time(r["rise"], tz) if r["rise"] else " ----"
            set_str     = fmt_time(r["set_"], tz) if r["set_"] else " -----"
            transit_str = f"{ttag(r['transit'])}{fmt_time(r['transit'], tz)}"                           if r["transit"] else "  ----   "
            anti_str    = f"{ttag(r.get('antitransit'))}{fmt_time(r.get('antitransit'), tz)}"                           if r.get("antitransit") else "  ----  "
            note = ""
            ru = u(r["rise"]); su = u(r["set_"])
            if ru and su and ns and ne:
                if su < ru: su += datetime.timedelta(days=1)
                vs = max(ru, ns); ve = min(su, ne)
                nvis_str = fmt_time(vs, tz) if ve > vs else " ----"
                end_str  = fmt_time(ve, tz) if ve > vs else " ----"
            else:
                nvis_str = end_str = " ----"

        print(fmt_row(r["body"], rise_str, transit_str, set_str,
                      anti_str, nvis_str, end_str, note))

    print(bar)
    print(f"  [D]/[N]  = transit during daytime / nighttime")
    print(f"  NVIS/END = night visibility window (overlap with sunset to sunrise)")
    for line in extra_footer:
        print(f"  {line}")
    print()
    print()
    print("=" * w)
    print()
    print()


def _sun_up_fn(sunrise_utc, sunset_utc, observer, sun_body, ts):
    """Return a sun_up_at(dt_utc) closure."""
    def sun_up_at(dt_utc):
        if dt_utc is None: return None
        UTC = datetime.timezone.utc
        dt = dt_utc if dt_utc.tzinfo else dt_utc.replace(tzinfo=UTC)
        if sunrise_utc is not None and sunset_utc is not None:
            sr = sunrise_utc if sunrise_utc.tzinfo else sunrise_utc.replace(tzinfo=UTC)
            ss = sunset_utc  if sunset_utc.tzinfo  else sunset_utc.replace( tzinfo=UTC)
            return sr <= dt <= ss
        t_c = ts.from_datetime(dt)
        return observer.at(t_c).observe(sun_body).apparent().altaz()[0].degrees > -0.8333
    return sun_up_at


def _get_night_info(eph, ts, date, observer, topos, tz):
    """Compute sunrise, sunset, and night window for the given date."""
    sun_body    = eph[SKYFIELD_NAMES["Sun"]]
    local_start = datetime.datetime(date.year, date.month, date.day, 0, 0, 0, tzinfo=tz)
    local_end   = datetime.datetime(date.year, date.month, date.day, 23, 59, 59, tzinfo=tz)
    t0s = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t1s = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))
    sr_t, sr_f = almanac.find_risings( observer, sun_body, t0s, t1s, horizon_degrees=-0.8333)
    ss_t, ss_f = almanac.find_settings(observer, sun_body, t0s, t1s, horizon_degrees=-0.8333)
    sunrise_utc = next((t.utc_datetime() for t, f in zip(sr_t, sr_f) if f), None)
    sunset_utc  = next((t.utc_datetime() for t, f in zip(ss_t, ss_f) if f), None)
    ns, ne = night_window(sunrise_utc, sunset_utc, date, tz, ts, observer, sun_body)
    sun_up_at = _sun_up_fn(sunrise_utc, sunset_utc, observer, sun_body, ts)
    return ns, ne, sun_up_at


def print_zodiac_risings_report(eph, ts, date, lat, lon, tz):
    """
    Print rising/transit/set/antitransit for zodiac signs and IAU constellations.

    For each sign/constellation:
      RISE      = when leading (start) boundary ecliptic point crosses horizon
      TRANSIT   = when midpoint ecliptic point culminates
      SET       = when trailing (end) boundary ecliptic point sets
      ANTITRANS = midpoint at lowest (~11h58m after transit)
      NVIS/END  = overlap with night window
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]

    night_start, night_end, sun_up_at = _get_night_info(eph, ts, date, observer, topos, tz)

    def make_rows(entries):
        rows = []
        for label, start_lon, mid_lon, end_lon in entries:
            ev_rise    = _compute_events(_ecl_lon_to_star(start_lon), observer, earth, ts, tz, date)
            ev_transit = _compute_events(_ecl_lon_to_star(mid_lon),   observer, earth, ts, tz, date)
            ev_set     = _compute_events(_ecl_lon_to_star(end_lon),   observer, earth, ts, tz, date)
            rows.append({
                "body":        label,
                "rise":        ev_rise["rise"],
                "transit":     ev_transit["transit"],
                "antitransit": ev_transit["antitransit"],
                "set_":        ev_set["set_"],
                "status":      ev_transit["status"],
            })
        return rows

    # Tropical zodiac: 12 equal 30 degree signs
    zodiac_entries = [
        (name, start % 360, (start + 15) % 360, end % 360)
        for name, start, end in ZODIAC
    ]
    _print_risings_table(
        "ZODIAC SIGN RISINGS (tropical / astrological)",
        make_rows(zodiac_entries), date, tz, night_start, night_end, sun_up_at)

    # IAU ecliptic constellations: 12 traditional constellations (Ophiuchus excluded;
    # Pisces merged from its two segments: 0-28.687° and 351.65-360°).
    iau_entries = []
    pisces_start = None
    for i, (start, name) in enumerate(IAU_ECL_BOUNDARIES):
        end = IAU_ECL_BOUNDARIES[i + 1][0] if i + 1 < len(IAU_ECL_BOUNDARIES) else 360.0
        if name == "Pisces" and start == 0.0:
            pisces_start = start   # first Pisces segment — record start, skip for now
            continue
        if name == "Pisces" and start > 300:
            # Second (main) Pisces segment — merge with the 0° wrap-around
            # Rise = leading edge of this segment (351.65°)
            # Transit = midpoint of full Pisces span (351.65° to 28.687° wrapping = ~10.17°)
            # Set = trailing edge of first segment (28.687°)
            mid = (351.650 + 360.0 + 28.687) / 2.0 % 360.0  # ~10.2°
            iau_entries.append(("Pisces", start, mid, 28.687))
            continue
        iau_entries.append((name, start, (start + end) / 2.0, end))
    _print_risings_table(
        "IAU CONSTELLATION RISINGS (astronomical)",
        make_rows(iau_entries), date, tz, night_start, night_end, sun_up_at)



def print_risings_report(eph, ts, date, lat, lon, tz,
                          include_behenian=False, include_brightest=False):
    """
    Print risings table for fixed stars (Behenian and/or brightest).
    Only prints when include_behenian or include_brightest is True.
    Planets are in the main positions table; zodiac/constellation risings
    are in print_zodiac_risings_report.
    """
    if not include_behenian and not include_brightest:
        return

    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]

    night_start, night_end, sun_up_at = _get_night_info(eph, ts, date, observer, topos, tz)

    rows = []
    seen = set()

    def add_stars(star_list):
        for entry in star_list:
            if len(entry) == 3:
                star_name, ecl_lat_val, star_obj = entry
            else:
                star_name, star_obj = entry[0], entry[-1]
                ecl_lat_val = 999.0  # unknown
            if star_obj is None or star_name in seen:
                continue
            seen.add(star_name)
            ev = _compute_events(star_obj, observer, earth, ts, tz, date)
            near_ecl = abs(ecl_lat_val) <= BRIGHTEST_ECL_LIMIT
            display = (star_name + " °") if near_ecl else star_name
            rows.append({
                "body":        display,
                "rise":        ev["rise"],
                "transit":     ev["transit"],
                "antitransit": ev["antitransit"],
                "set_":        ev["set_"],
                "status":      ev["status"],
            })

    behenian_names = set()
    if include_behenian:
        beh_list = [(n, 0.0, s) for n, s in get_behenian_stars()]
        add_stars(beh_list)
        behenian_names = {n for n, _, _ in beh_list}
    # Note: Behenian stars already get ° from add_stars (ecl_lat=0.0 ≤ BRIGHTEST_ECL_LIMIT)
    if include_brightest:
        add_stars(get_brightest_stars())

    # Mark Behenian stars with * in the body field (strip ° for name lookup)
    for r in rows:
        base = r["body"].replace(" °", "").rstrip()
        if base in behenian_names:
            r["body"] = r["body"] + " *"

    if not rows:
        return

    UTC = datetime.timezone.utc
    def sort_key(r):
        if r["status"] == "circumpolar":
            return (0, datetime.datetime.min.replace(tzinfo=UTC))
        if r["status"] == "never":
            return (2, datetime.datetime.max.replace(tzinfo=UTC))
        rise = r["rise"]
        if rise is None:
            return (1, datetime.datetime.max.replace(tzinfo=UTC))
        return (1, rise if rise.tzinfo else rise.replace(tzinfo=UTC))

    rows.sort(key=sort_key)
    _print_risings_table(
        "STAR RISINGS & SETTINGS",
        rows, date, tz, night_start, night_end, sun_up_at,
        extra_footer=(
            f"°  = star within 10° of ecliptic (planets can pass nearby)",
            f"*  = Behenian fixed star",
        ))


# ─────────────────────────────────────────────
#  PLANETARY INGRESS TABLE  (--ingress)
# ─────────────────────────────────────────────
#
# When does each body next ENTER each tropical sign and each IAU constellation?
# Uses geocentric apparent ecliptic longitudes, so the times are the same for
# every observer (--lat/--lon do not matter).  Entering a region by moving
# backwards across its boundary (retrograde) also counts as entering it.

import numpy as _np

INGRESS_PLANETS = ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]

# Search window (days) per body.  It must cover a FULL trip round the zodiac, so
# the return to the starting sign is found, plus slack for each planet's swing
# about its mean motion (Mercury up to 28 deg and Venus up to 47 deg from the
# Sun; Jupiter's and Saturn's parallax loops).  Capped at the DE421 limit at
# run time.
INGRESS_HORIZON_DAYS = {
    "Moon": 33, "Sun": 370, "Mercury": 430, "Venus": 470,
    "Mars": 900, "Jupiter": 4600, "Saturn": 11200,
}

# Sampling interval (days).  Must be short enough that a body crosses at most
# one boundary per step; the narrowest region is Scorpius (6.6 deg).
INGRESS_STEP_DAYS = {
    "Moon": 1 / 12, "Sun": 1.0, "Mercury": 0.25, "Venus": 0.5,
    "Mars": 0.5, "Jupiter": 1.0, "Saturn": 1.0,
}


def _wrap180(x):
    """Wrap an angle (or array of angles) in degrees into [-180, 180)."""
    return (x + 180.0) % 360.0 - 180.0


def _ingress_sign_regions():
    """[(name, start_lon)] for the 12 tropical signs, in longitude order."""
    return [(name, float(start)) for name, start, _end in ZODIAC]


def _ingress_constellation_regions():
    """
    [(name, start_lon)] for the IAU ecliptic constellations, in longitude order.
    IAU_ECL_BOUNDARIES lists Pisces twice (at 0 deg and at 351.65 deg) because
    it straddles 0 deg.  0 deg is not a real boundary, so the leading entry is
    dropped and the 351.65 deg entry stands for the whole of Pisces.
    """
    pairs = [(name, float(start)) for start, name in IAU_ECL_BOUNDARIES]
    if len(pairs) > 1 and pairs[0][1] == 0.0 and pairs[0][0] == pairs[-1][0]:
        pairs = pairs[1:]
    return sorted(pairs, key=lambda p: p[1])


def find_region_ingresses(lon_fn, tt0, tt1, step, regions):
    """
    Find when a moving body ENTERS the regions of a cyclic division of the
    ecliptic.

    lon_fn   callable: array of TT Julian dates -> array of longitudes (deg)
    tt0,tt1  search window (TT Julian dates)
    step     sampling interval in days
    regions  [(name, start_lon)] sorted by start_lon; region k runs from
             start_lon[k] up to start_lon[k+1] (cyclically)

    Returns (current_index, entries, reentry).

    entries[k]  first time the body enters region k inside the window, as
                {"tt": <TT Julian date>, "retrograde": <bool>}, or None.  The
                region the body occupies at tt0 is always None.
    reentry     when the body RETURNS to its starting region: the first entry
                into it after the body has been through every other region
                (so a brief retrograde dip out of the region and back does not
                count).  None if the circuit is not completed inside the window.
    """
    n      = len(regions)
    starts = _np.array([s for _, s in regions], dtype=float)

    tts  = _np.append(_np.arange(tt0, tt1, step), tt1)
    lons = _np.asarray(lon_fn(tts), dtype=float) % 360.0
    cur  = int(_np.searchsorted(starts, lons[0], side="right") - 1) % n

    motion = _wrap180(lons[1:] - lons[:-1])      # signed motion over each step

    first    = {}      # region -> (interval, boundary, direction) of its first entry
    cur_hits = []      # every crossing INTO the starting region
    for k, b in enumerate(starts):
        x0 = _wrap180(lons[:-1] - b)
        x1 = x0 + motion
        crossed_up   = (x0 < 0) & (x1 >= 0)      # forward across b: enters region k
        crossed_down = (x0 >= 0) & (x1 < 0)      # backward across b: enters region k-1
        for mask, region, direction in ((crossed_up, k, +1),
                                        (crossed_down, (k - 1) % n, -1)):
            hits = _np.nonzero(mask)[0]
            if len(hits) == 0:
                continue
            if region == cur:
                cur_hits.extend((int(i), float(b), direction) for i in hits)
                continue
            i = int(hits[0])
            if region not in first or i < first[region][0]:
                first[region] = (i, float(b), direction)

    # The body has "returned" once it has been through every other region
    ret = None
    if len(first) == n - 1:
        i_all = max(v[0] for v in first.values())
        later = [h for h in cur_hits if h[0] > i_all]
        if later:
            ret = min(later, key=lambda h: h[0])

    jobs = list(first.items())
    if ret is not None:
        jobs.append(("return", ret))

    entries = [None] * n
    reentry = None
    if jobs:
        idx    = _np.array([v[0] for _, v in jobs])
        bnd    = _np.array([v[1] for _, v in jobs])
        lo     = tts[idx]
        hi     = tts[idx + 1]
        neg_lo = _wrap180(lons[idx] - bnd) < 0   # which side of b we start on

        # Vectorised bisection on all crossings at once
        for _ in range(30):
            mid  = 0.5 * (lo + hi)
            xm   = _wrap180(_np.asarray(lon_fn(mid), dtype=float) - bnd)
            same = (xm < 0) == neg_lo
            lo   = _np.where(same, mid, lo)
            hi   = _np.where(same, hi, mid)
        t_cross = 0.5 * (lo + hi)

        for (key, v), t in zip(jobs, t_cross):
            e = {"tt": float(t), "retrograde": v[2] < 0}
            if key == "return":
                reentry = e
            else:
                entries[key] = e

    return cur, entries, reentry


def _geocentric_lon_fn(eph, ts, planet_name):
    """Return lon_fn(tt_array) -> geocentric apparent ecliptic longitude (deg)."""
    earth = eph["earth"]
    body  = eph[SKYFIELD_NAMES[planet_name]]

    def lon_fn(tt):
        t = ts.tt_jd(_np.atleast_1d(_np.asarray(tt, dtype=float)))
        _, lon, _ = earth.at(t).observe(body).apparent().frame_latlon(ecliptic_frame)
        return lon.degrees % 360.0

    return lon_fn


def _ingress_sort_key(row):
    """Current region first, then by entry time, then regions never entered."""
    if row["current"]:
        return (0, 0.0)
    if row["enters"] is None:
        return (2, 0.0)
    return (1, row["enters"].timestamp())


def compute_ingresses(eph, ts, start_date, tz):
    """
    For every body: when does it first enter each tropical sign and each IAU
    constellation after local noon on start_date?

    Returns a list of dicts (one per body) with keys: planet, lon,
    searched_through, signs, constellations.  signs / constellations are lists
    of {name, current, reentry, enters (UTC datetime or None), retrograde}:
    the current region first, then the other regions chronologically (never-
    entered ones last), and finally a closing row for the return to the
    current region.
    """
    noon_local = datetime.datetime(start_date.year, start_date.month,
                                   start_date.day, 12, 0, 0, tzinfo=tz)
    tt0      = ts.from_datetime(noon_local.astimezone(datetime.timezone.utc)).tt
    tt_limit = ts.utc(2053, 10, 1).tt              # DE421 coverage ends 2053-10-09
    if tt0 >= tt_limit:
        return []

    sign_regions = _ingress_sign_regions()
    con_regions  = _ingress_constellation_regions()

    def to_utc(tt):
        return ts.tt_jd(tt).utc_datetime()

    result = []
    for name in INGRESS_PLANETS:
        tt1    = min(tt0 + INGRESS_HORIZON_DAYS[name], tt_limit)
        step   = INGRESS_STEP_DAYS[name]
        lon_fn = _geocentric_lon_fn(eph, ts, name)
        lon_now = float(lon_fn(_np.array([tt0]))[0])

        entry = {"planet": name, "lon": lon_now, "searched_through": to_utc(tt1)}
        for key, regions in (("signs", sign_regions),
                             ("constellations", con_regions)):
            cur, entries, reentry = find_region_ingresses(lon_fn, tt0, tt1, step, regions)
            rows = []
            for k, (rname, _start) in enumerate(regions):
                e = entries[k]
                rows.append({
                    "name":       rname,
                    "current":    k == cur,
                    "reentry":    False,
                    "enters":     to_utc(e["tt"]) if e else None,
                    "retrograde": bool(e and e["retrograde"]),
                })
            rows.sort(key=_ingress_sort_key)       # stable: keeps zodiac order for ties
            rows.append({                          # closing row: back to where it started
                "name":       regions[cur][0],
                "current":    False,
                "reentry":    True,
                "enters":     to_utc(reentry["tt"]) if reentry else None,
                "retrograde": bool(reentry and reentry["retrograde"]),
            })
            entry[key] = rows
        result.append(entry)
    return result


def print_ingress_report(eph, ts, start_date, lat, lon, tz):
    """Print when each body enters each tropical sign and IAU constellation."""
    data = compute_ingresses(eph, ts, start_date, tz)

    IW = dict(sign=12, sent=24, con=13, cent=24)

    def fmt_irow(sign, sent, con, cent):
        return (f"  {sign:<{IW['sign']}} {sent:<{IW['sent']}}"
                f"  {con:<{IW['con']}}  {cent:<{IW['cent']}}")

    def entry_text(row):
        if row["current"]:
            return "(current)"
        if row["enters"] is None:
            return "---"
        txt = row["enters"].astimezone(tz).strftime("%a %b %d %Y %H:%M")
        return txt + (" Rx" if row["retrograde"] else "")

    hdr   = fmt_irow("SIGN", "ENTERS", "CONSTELLATION", "ENTERS")
    bar   = "-" * len(hdr)
    width = len(hdr)

    print()
    print()
    print("=" * width)
    print(f"  PLANETARY INGRESSES  --  from {start_date.strftime('%A, %B %d, %Y')} (local noon)")
    print("=" * width)

    if not data:
        print("  Start date is beyond the ephemeris coverage (DE421 ends 2053-10-09).")
        print("=" * width)
        print()
        print()
        return

    for d in data:
        signs = d["signs"]
        cons  = d["constellations"]
        ends  = d["searched_through"].astimezone(tz).strftime("%b %d %Y")
        print()
        print(f"  {d['planet'].upper()}   now in {signs[0]['name']} "
              f"({d['lon'] % 30:.1f} deg) / {cons[0]['name']}   "
              f"[searched through {ends}]")
        print(bar)
        print(hdr)
        print(bar)
        for i in range(max(len(signs), len(cons))):
            s = signs[i] if i < len(signs) else None
            c = cons[i]  if i < len(cons)  else None
            print(fmt_irow(s["name"] if s else "", entry_text(s) if s else "",
                           c["name"] if c else "", entry_text(c) if c else ""))

    print(bar)
    print("  ENTERS      = first time the body crosses into the sign/constellation")
    print("  Rx          = entered by moving backwards (retrograde)")
    print("  (current)   = the body is already in it at the start date")
    print("  last row    = the body's return to the sign/constellation in the first row,")
    print("                once it has been through all the others")
    print("  ---         = no entry within the search window (it ends 2053-10-09 for DE421)")
    print("  Longitudes are geocentric apparent; times are local and the same for any location.")
    print()
    print()
    print("=" * width)
    print()
    print()


def build_ingress_json(eph, ts, start_date, lat, lon, tz):
    """Return ingress data as a dict keyed by body, for --json output."""
    def rows_json(rows):
        return [{"name":       r["name"],
                 "current":    r["current"],
                 "reentry":    r["reentry"],
                 "enters":     _fmt_local(r["enters"], tz),
                 "retrograde": r["retrograde"]} for r in rows]

    out = {}
    for d in compute_ingresses(eph, ts, start_date, tz):
        out[d["planet"]] = {
            "longitude_deg":    round(d["lon"], 4),
            "searched_through": _fmt_local(d["searched_through"], tz),
            "signs":            rows_json(d["signs"]),
            "constellations":   rows_json(d["constellations"]),
        }
    return out


# ─────────────────────────────────────────────
#  ASPECT APPROACH  (closing / widening + closest approach)
# ─────────────────────────────────────────────
#
# For each conjunction / opposition in the daily table: is it tightening or
# loosening, and when is (or was) its closest approach?  The measure is the
# ecliptic-longitude offset from exact that the table already uses, computed
# for the same observer, so these numbers agree with the table.

# Search half-window and sampling step (days).  Pairs involving the Moon close
# and open within hours, so they get a short, fine window; everything else
# gets a long window because slow pairs (Jupiter/Saturn) take months.
APPROACH_HALF_WINDOW_DAYS = {"fast": 6.0, "slow": 400.0}
APPROACH_STEP_DAYS        = {"fast": 1 / 12, "slow": 0.25}


def find_closest_approach(d_fn, tt0, half_window, step):
    """
    d_fn         vectorised callable: array of TT Julian dates -> signed offset
                 (deg) of the aspect from exact, in [-180, 180)
    tt0          reference time (TT Julian date)
    half_window  how far either side of tt0 to look (days)
    step         sampling interval (days)

    Trend is "closing" if |offset| is shrinking at tt0, else "widening".  The
    closest approach is the first local minimum of |offset| found by walking
    FORWARD in time when closing (the coming exact aspect or near miss) or
    BACKWARD when widening (the one that has just passed).

    Returns {"trend", "tt", "min_off"}; tt / min_off are None when no minimum
    lies inside the window.
    """
    n   = int(round(half_window / step))
    tts = tt0 + _np.arange(-n, n + 1) * step
    a   = _np.abs(_np.asarray(d_fn(tts), dtype=float))
    i0  = n

    closing = bool(a[i0 + 1] < a[i0 - 1])
    trend   = "closing" if closing else "widening"

    j = None
    if closing:
        for k in range(i0, len(a) - 1):
            if a[k] <= a[k - 1] and a[k] < a[k + 1]:
                j = k
                break
    else:
        for k in range(i0, 0, -1):
            if a[k] <= a[k + 1] and a[k] < a[k - 1]:
                j = k
                break
    if j is None:
        return {"trend": trend, "tt": None, "min_off": None}

    # Refine inside [tts[j-1], tts[j+1]] with repeated fine grids
    lo, hi = float(tts[j - 1]), float(tts[j + 1])
    for _ in range(5):
        g = _np.linspace(lo, hi, 101)
        v = _np.abs(_np.asarray(d_fn(g), dtype=float))
        k = int(_np.argmin(v))
        lo, hi = float(g[max(k - 1, 0)]), float(g[min(k + 1, 100)])
    t_star  = 0.5 * (lo + hi)
    min_off = float(_np.abs(_np.asarray(d_fn(_np.array([t_star])), dtype=float))[0])
    return {"trend": trend, "tt": t_star, "min_off": min_off}


def aspect_approach(eph, ts, observer, name_a, name_b, aspect, t_now):
    """
    Closing/widening and closest approach for one listed aspect.
    aspect is "conj" or "opp"; t_now is a Skyfield Time (the table's local noon).

    Returns a dict, or None if the search could not be run (for example near
    the edge of the ephemeris):
      trend           "closing" or "widening"
      when            UTC datetime of the closest approach, or None
      days_from_now   signed days from t_now (negative = in the past), or None
      min_off_deg     longitude offset from exact at that moment, or None
      true_off_deg    true on-sky offset from exact at that moment, or None
      window_days     half-window that was searched
    """
    key    = "fast" if "Moon" in (name_a, name_b) else "slow"
    half   = APPROACH_HALF_WINDOW_DAYS[key]
    step   = APPROACH_STEP_DAYS[key]
    target = 0.0 if aspect == "conj" else 180.0
    body_a = eph[SKYFIELD_NAMES[name_a]]
    body_b = eph[SKYFIELD_NAMES[name_b]]

    def d_fn(tt):
        t   = ts.tt_jd(_np.atleast_1d(_np.asarray(tt, dtype=float)))
        obs = observer.at(t)
        _, lon_a, _ = obs.observe(body_a).apparent().frame_latlon(ecliptic_frame)
        _, lon_b, _ = obs.observe(body_b).apparent().frame_latlon(ecliptic_frame)
        return _wrap180(lon_a.degrees - lon_b.degrees - target)

    try:
        res = find_closest_approach(d_fn, float(t_now.tt), half, step)
        when = days = true_off = None
        if res["tt"] is not None:
            t_star = ts.tt_jd(res["tt"])
            obs    = observer.at(t_star)
            sep    = obs.observe(body_a).apparent().separation_from(
                     obs.observe(body_b).apparent()).degrees
            true_off = float(sep if aspect == "conj" else 180.0 - sep)
            when     = t_star.utc_datetime()
            days     = res["tt"] - float(t_now.tt)
    except Exception:
        return None

    return {"trend": res["trend"], "when": when, "days_from_now": days,
            "min_off_deg": res["min_off"], "true_off_deg": true_off,
            "window_days": half}


def _fmt_days_rel(days):
    """Signed days -> 'in 2.1 days', '5.0 hours ago', 'in 3.4 months'."""
    ad = abs(days)
    if ad < 1.0:
        txt = f"{ad * 24:.1f} hours"
    elif ad < 120:
        txt = f"{ad:.1f} days"
    else:
        txt = f"{ad / 30.4375:.1f} months"
    return f"in {txt}" if days >= 0 else f"{txt} ago"


def format_approach(ap, tz):
    """One-line description of an aspect_approach() result ('' if unavailable)."""
    if ap is None:
        return ""
    if ap["when"] is None:
        return (f"{ap['trend']}; no closest approach within "
                f"+/-{ap['window_days']:.0f} days")
    days  = ap["days_from_now"]
    fmt   = "%a %b %d %Y %H:%M" if abs(days) > 300 else "%a %b %d %H:%M"
    when  = ap["when"].astimezone(tz).strftime(fmt)
    exact = ap["min_off_deg"] < 0.05
    txt   = f"{ap['trend']}: {'exact' if exact else 'closest'} {when} ({_fmt_days_rel(days)})"
    if not exact:
        txt += f", {ap['min_off_deg']:.1f} deg from exact"
    txt += f"; true offset {ap['true_off_deg']:.1f} deg"
    return txt


def print_eclipse_report(eph, ts, start_date, lat, lon, tz):
    """Print next partial and total eclipses (lunar and solar)."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    width = 70
    bar   = "-" * width

    print()
    print()
    print("=" * width)
    print(f"  ECLIPSE FORECAST  (from {start_date} through 2053-10-09)")
    print("=" * width)
    print(f"  {'TYPE':<22} {'DATE':<14} {'TIME (local)':>12}  KIND")
    print(bar)

    eclipses = find_eclipses(eph, ts, start_date, observer, tz)

    rows = [
        ("Lunar  partial",  eclipses["lunar_partial"]),
        ("Lunar  total",    eclipses["lunar_total"]),
        ("Solar  partial",  eclipses["solar_partial"]),
        ("Solar  total",    eclipses["solar_total"]),
    ]
    for label, entry in rows:
        if entry is None:
            print(f"  {label:<22} {'none found before 2053'}")
        else:
            date_str = entry["date"].strftime("%a %b %d %Y")
            time_str = fmt_time(entry["time_utc"], tz)
            print(f"  {label:<22} {date_str:<14} {time_str:>12}  {entry['kind']}")

    print(bar)
    print("  Lunar eclipse times = peak eclipse (geocentric; visible if Moon is up)")
    print("  Solar eclipse times = moment of closest approach at your location")
    print()
    print()
    print("=" * width)
    print()
    print()


# ─────────────────────────────────────────────
#  JSON OUTPUT
# ─────────────────────────────────────────────

def _fmt_local(dt_utc, tz):
    """ISO-8601 local datetime string, or None."""
    if dt_utc is None:
        return None
    return dt_utc.astimezone(tz).strftime("%Y-%m-%dT%H:%M")


def build_daily_json(eph, ts, date, lat, lon, tz):
    """Return a dict with the same data as print_report."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
    t_noon     = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))

    # Search a 36-hour window starting at local midnight so that planets
    # which rise during the day and set after midnight (e.g. Jupiter) still
    # have their set time found.  The extra 12 hours beyond local midnight
    # is trimmed to the next-day noon so transits beyond that are ignored.
    local_start = datetime.datetime(date.year, date.month, date.day,  0, 0, 0, tzinfo=tz)
    local_end   = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz) + datetime.timedelta(days=1)
    t0 = ts.from_datetime(local_start.astimezone(datetime.timezone.utc))
    t1 = ts.from_datetime(local_end.astimezone(datetime.timezone.utc))

    sun_body = eph[SKYFIELD_NAMES["Sun"]]
    sun_rise_times, sun_rise_flags = almanac.find_risings(observer,  sun_body, t0, t1, horizon_degrees=-0.8333)
    sun_set_times,  sun_set_flags  = almanac.find_settings(observer, sun_body, t0, t1, horizon_degrees=-0.8333)
    real_sunrises = [t.utc_datetime() for t, f in zip(sun_rise_times, sun_rise_flags) if f]
    real_sunsets  = [t.utc_datetime() for t, f in zip(sun_set_times,  sun_set_flags)  if f]
    sunrise_utc = real_sunrises[0] if real_sunrises else None
    sunset_utc  = real_sunsets[0]  if real_sunsets  else None

    night_start, night_end = night_window(
        sunrise_utc, sunset_utc, date, tz, ts, observer, sun_body)

    def sun_up_at(dt_utc):
        if dt_utc is None:
            return None
        if sunrise_utc is not None and sunset_utc is not None:
            return sunrise_utc <= dt_utc <= sunset_utc
        t_check = ts.from_datetime(dt_utc.replace(tzinfo=datetime.timezone.utc))
        alt, _, _ = observer.at(t_check).observe(sun_body).apparent().altaz()
        return alt.degrees > -0.8333

    phase, illum = get_moon_phase(eph, ts, t_noon)
    eclipse_warnings = check_eclipses(eph, ts, date)

    planets = []
    bodies_lon = {}
    bodies_rx  = {}
    for name in ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
        ecl_lon, ra, dec = get_body_position(eph, ts, name, t_noon, observer)
        sign        = zodiac_sign(ecl_lon)
        retrograde  = is_retrograde(eph, ts, name, t_noon)
        deg_in_sign = ecl_lon % 30

        rise_utc, culmination_utc, set_utc, nadir_utc, status = find_events(
            eph, ts, name, date, observer, topos, tz)

        vis_start, vis_end = planet_night_visibility(
            rise_utc, set_utc, status, night_start, night_end)

        planets.append({
            "name":             name,
            "ecliptic_lon":     round(ecl_lon, 4),
            "sign":             sign,
            "deg_in_sign":      round(deg_in_sign, 2),
            "retrograde":       retrograde,
            "status":           status,
            "rise":             _fmt_local(rise_utc, tz),
            "transit":          _fmt_local(culmination_utc, tz),
            "transit_daytime":  sun_up_at(culmination_utc),
            "set":              _fmt_local(set_utc, tz),
            "antitransit":      _fmt_local(nadir_utc, tz),
            "night_vis_start":  _fmt_local(vis_start, tz),
            "night_vis_end":    _fmt_local(vis_end, tz),
        })
        bodies_lon[name] = ecl_lon
        bodies_rx[name]  = retrograde

    conjunctions = []
    for a, b, diff, aspect in check_conjunctions(bodies_lon):
        ap = aspect_approach(eph, ts, observer, a, b, aspect, t_noon)
        conjunctions.append({
            "body_a": a, "body_b": b, "separation_deg": diff, "aspect": aspect,
            "tight": diff <= 3.0,
            "approach": None if ap is None else {
                "trend":                   ap["trend"],
                "closest_local":           _fmt_local(ap["when"], tz) if ap["when"] else None,
                "days_from_noon":          None if ap["days_from_now"] is None else round(ap["days_from_now"], 3),
                "min_from_exact_deg":      None if ap["min_off_deg"]  is None else round(ap["min_off_deg"], 3),
                "true_offset_deg":         None if ap["true_off_deg"] is None else round(ap["true_off_deg"], 3),
                "search_half_window_days": ap["window_days"],
            },
        })

    return {
        "date":              date.isoformat(),
        "location":          {"lat": lat, "lon": lon, "timezone": tz.key},
        "moon_phase":        {"phase": phase, "illumination_pct": illum},
        "eclipse_warnings":  eclipse_warnings,
        "planets":           planets,
        "conjunctions":      conjunctions,
    }


def build_nighttransit_json(eph, ts, start_date, lat, lon, tz):
    """Return a dict with the same data as print_night_transit_report."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    rows = []
    for name in ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]:
        if name == "Sun":
            rows.append({"name": "Sun", "note": "always daytime transit",
                         "date": None, "peak_local": None, "sign": None,
                         "deg_in_sign": None, "type": None})
            continue

        result = find_next_night_peak(eph, ts, name, start_date, observer, topos, tz)
        if result is None:
            rows.append({"name": name, "note": "no visibility found",
                         "date": None, "peak_local": None, "sign": None,
                         "deg_in_sign": None, "type": None})
            continue

        sign        = zodiac_sign(result["ecl_lon"])
        deg_in_sign = round(result["ecl_lon"] % 30, 2)
        peak_local  = _fmt_local(result["peak_utc"], tz)
        type_str    = "transit" if result.get("is_transit") else "night peak"
        note        = "full moon" if result.get("full_moon") else None

        rows.append({
            "name":        name,
            "date":        result["date"].isoformat(),
            "peak_local":  peak_local,
            "sign":        sign,
            "deg_in_sign": deg_in_sign,
            "type":        type_str,
            "note":        note,
        })

    return {
        "start_date": start_date.isoformat(),
        "location":   {"lat": lat, "lon": lon, "timezone": tz.key},
        "planets":    rows,
    }


def build_eclipses_json(eph, ts, start_date, lat, lon, tz):
    """Return a dict with the same data as print_eclipse_report."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos

    eclipses = find_eclipses(eph, ts, start_date, observer, tz)

    def fmt_entry(e):
        if e is None:
            return None
        return {
            "date":        e["date"].isoformat(),
            "time_local":  _fmt_local(e["time_utc"], tz),
            "time_utc":    e["time_utc"].strftime("%Y-%m-%dT%H:%M") + "Z",
            "kind":        e["kind"],
        }

    return {
        "start_date":     start_date.isoformat(),
        "ephemeris_limit": "2053-10-01",
        "location":       {"lat": lat, "lon": lon, "timezone": tz.key},
        "lunar_partial":  fmt_entry(eclipses["lunar_partial"]),
        "lunar_total":    fmt_entry(eclipses["lunar_total"]),
        "solar_partial":  fmt_entry(eclipses["solar_partial"]),
        "solar_total":    fmt_entry(eclipses["solar_total"]),
    }


def build_brightest_json(eph, ts, date, lat, lon, tz):
    """Return brightest-stars aspects as a list for --json output."""
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]

    local_noon = datetime.datetime(date.year, date.month, date.day, 12, 0, 0, tzinfo=tz)
    t_noon     = ts.from_datetime(local_noon.astimezone(datetime.timezone.utc))

    sun_lon, _, _ = get_body_position(eph, ts, "Sun", t_noon, observer)
    stars = get_brightest_stars()
    planets_list = ["Sun", "Moon", "Mercury", "Venus", "Mars", "Jupiter", "Saturn"]

    rows = []
    for star_name, ecl_lat, star_obj in stars:
        if star_obj is None:
            continue
        can_conjunct = abs(ecl_lat) <= BRIGHTEST_ECL_LIMIT
        star_lon = behenian_ecl_lon(star_obj, earth, ts, t_noon)
        s_astr   = earth.at(t_noon).observe(star_obj).apparent()
        star_sun_sep = _bright_star_sun_sep(star_obj, earth, ts, t_noon, sun_lon)
        vis = "night" if star_sun_sep > 15.0 else "solar glare"

        aspects = []
        for planet_name in planets_list:
            ecl_lon, _, _ = get_body_position(eph, ts, planet_name, t_noon, observer)
            p_astr  = earth.at(t_noon).observe(eph[SKYFIELD_NAMES[planet_name]]).apparent()
            ang_sep = p_astr.separation_from(s_astr).degrees
            lon_sep = ecl_separation(ecl_lon, star_lon)
            if lon_sep > BRIGHTEST_WARN:
                continue
            in_ang_orb = ang_sep <= BRIGHTEST_ORB
            in_lon_orb = lon_sep <= BRIGHTEST_ORB
            if in_ang_orb:
                status = "ORB"
                approach_local = None
            elif in_lon_orb:
                status = "LONG ORB"
                approach_local = None
            else:
                approach_dt = find_conjunction_time(
                    planet_name, star_name, date, eph, ts, observer, topos, tz)
                if approach_dt is None:
                    continue
                status = "approaching"
                approach_local = _fmt_local(approach_dt, tz)
            aspects.append({
                "planet":        planet_name,
                "ang_sep_deg":   round(ang_sep, 2),
                "lon_sep_deg":   round(lon_sep, 2),
                "status":        status,
                "approach_local": approach_local,
            })

        if aspects:
            b_sign    = zodiac_sign(star_lon)
            b_const   = star_true_constellation(star_obj, earth, ts, t_noon)
            b_consign, _ = astronomical_constellation(star_lon)
            rows.append({
                "star":          star_name,
                "sign":          b_sign,
                "constellation": b_const,
                "const_sign":    b_consign,
                "visible":       vis,
                "aspects":       aspects,
            })
    return rows


def build_risings_json(eph, ts, date, lat, lon, tz,
                        include_behenian=False, include_brightest=False):
    """
    Return rising/transit/set/antitransit data for --json output.
    Includes zodiac signs, IAU constellations, and optionally stars.
    """
    lon_sign = E if lon >= 0 else -E
    topos    = wgs84.latlon(lat * N, abs(lon) * lon_sign)
    observer = eph["earth"] + topos
    earth    = eph["earth"]

    _, _, sun_up_at = _get_night_info(eph, ts, date, observer, topos, tz)

    def ev_to_dict(ev, label, kind):
        def fl(dt):
            return _fmt_local(dt, tz) if dt else None
        return {
            "body":        label,
            "kind":        kind,
            "rise":        fl(ev["rise"]),
            "transit":     fl(ev["transit"]),
            "antitransit": fl(ev.get("antitransit")),
            "set":         fl(ev["set_"]),
            "status":      ev["status"],
        }

    out = {}

    # Zodiac signs
    zodiac_rows = []
    for name, start, end in ZODIAC:
        mid = (start + 15) % 360
        ev_r = _compute_events(_ecl_lon_to_star(start % 360), observer, earth, ts, tz, date)
        ev_t = _compute_events(_ecl_lon_to_star(mid),         observer, earth, ts, tz, date)
        ev_s = _compute_events(_ecl_lon_to_star(end % 360),   observer, earth, ts, tz, date)
        zodiac_rows.append({
            "body":        name,
            "kind":        "zodiac_sign",
            "rise":        _fmt_local(ev_r["rise"],    tz),
            "transit":     _fmt_local(ev_t["transit"], tz),
            "antitransit": _fmt_local(ev_t.get("antitransit"), tz),
            "set":         _fmt_local(ev_s["set_"],    tz),
            "status":      ev_t["status"],
        })
    out["zodiac_risings"] = zodiac_rows

    # IAU constellations: 12 traditional (Ophiuchus excluded; Pisces merged)
    iau_rows = []
    for i, (start, name) in enumerate(IAU_ECL_BOUNDARIES):
        end = IAU_ECL_BOUNDARIES[i + 1][0] if i + 1 < len(IAU_ECL_BOUNDARIES) else 360.0
        if name == "Pisces" and start == 0.0:
            continue   # handled below as merged segment
        if name == "Pisces" and start > 300:
            mid = (351.650 + 360.0 + 28.687) / 2.0 % 360.0
            rise_lon, mid_lon, set_lon = start, mid, 28.687
        else:
            rise_lon, mid_lon, set_lon = start, (start + end) / 2.0, end
        ev_r = _compute_events(_ecl_lon_to_star(rise_lon), observer, earth, ts, tz, date)
        ev_t = _compute_events(_ecl_lon_to_star(mid_lon),  observer, earth, ts, tz, date)
        ev_s = _compute_events(_ecl_lon_to_star(set_lon),  observer, earth, ts, tz, date)
        iau_rows.append({
            "body":        name,
            "kind":        "iau_constellation",
            "rise":        _fmt_local(ev_r["rise"],    tz),
            "transit":     _fmt_local(ev_t["transit"], tz),
            "antitransit": _fmt_local(ev_t.get("antitransit"), tz),
            "set":         _fmt_local(ev_s["set_"],    tz),
            "status":      ev_t["status"],
        })
    out["constellation_risings"] = iau_rows

    # Stars
    if include_behenian or include_brightest:
        star_rows = []
        seen = set()
        def add_stars(star_list):
            for entry in star_list:
                if len(entry) == 3:
                    star_name, _, star_obj = entry
                else:
                    star_name, star_obj = entry[0], entry[-1]
                if star_obj is None or star_name in seen:
                    continue
                seen.add(star_name)
                ev = _compute_events(star_obj, observer, earth, ts, tz, date)
                star_rows.append({
                    "body":        star_name,
                    "kind":        "star",
                    "rise":        _fmt_local(ev["rise"],    tz),
                    "transit":     _fmt_local(ev["transit"], tz),
                    "antitransit": _fmt_local(ev.get("antitransit"), tz),
                    "set":         _fmt_local(ev["set_"],    tz),
                    "status":      ev["status"],
                })
        if include_behenian:
            add_stars([(n, 0.0, s) for n, s in get_behenian_stars()])
        if include_brightest:
            add_stars(get_brightest_stars())
        out["star_risings"] = star_rows

    return out


def output_json(args, eph, ts, start_date, lat, lon, tz):
    """Collect all requested reports into one JSON object and print it."""
    out = {}

    # Build one entry per --days
    daily = []
    for i in range(args.days):
        d = start_date + datetime.timedelta(days=i)
        entry = build_daily_json(eph, ts, d, lat, lon, tz)
        if args.behenian:
            entry["behenian"] = build_behenian_json(eph, ts, d, lat, lon, tz)["aspects"]
        if args.brightest:
            entry["brightest"] = build_brightest_json(eph, ts, d, lat, lon, tz)
        if args.nighttransit:
            entry["night_transit"] = build_nighttransit_json(eph, ts, d, lat, lon, tz)
            if args.behenian:
                entry["behenian_night"] = build_behenian_night_json(eph, ts, d, lat, lon, tz)["stars"]
        if args.risings:
            entry["risings"] = build_risings_json(
                eph, ts, d, lat, lon, tz,
                include_behenian=args.behenian,
                include_brightest=args.brightest)
        daily.append(entry)
    out["almanac"] = daily

    if args.eclipses:
        out["eclipses"] = build_eclipses_json(eph, ts, start_date, lat, lon, tz)

    if args.equinoxes:
        out["equinoxes"] = build_equinox_json(eph, ts, start_date, lat, lon, tz)

    if args.ingress:
        out["ingress"] = build_ingress_json(eph, ts, start_date, lat, lon, tz)

    print(json.dumps(out, indent=2, default=str))


# ─────────────────────────────────────────────
#  ENTRY POINT
# ─────────────────────────────────────────────

def main():
    # Load config file first; CLI args override config values when provided.
    cfg_lat, cfg_lon, cfg_tz_str = load_config()

    parser = argparse.ArgumentParser(
        description="✦ Astro Magick — Astronomical almanac for magickal practice",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python3 astro_magick.py
  python3 astro_magick.py --date 2026-06-21
  python3 astro_magick.py --lat 51.5074 --lon -0.1278 --timezone Europe/London
  python3 astro_magick.py --days 7
  python3 astro_magick.py --lat 89.9 --lon 0.0 --timezone UTC

Config file: astro_magick.cfg (created automatically on first run)
Ephemeris:   de421.bsp (~17MB, downloaded automatically on first run)
        """
    )
    parser.add_argument("--lat",      type=float, default=None,
                        help=f"Latitude  (config: {cfg_lat})")
    parser.add_argument("--lon",      type=float, default=None,
                        help=f"Longitude (config: {cfg_lon})")
    parser.add_argument("--timezone", type=str,   default=None,
                        help=f"IANA timezone name (config: {cfg_tz_str})")
    parser.add_argument("--date",     type=str,   default=None,
                        help="Date YYYY-MM-DD (default: today)")
    parser.add_argument("--days",        type=int,   default=1,
                        help="Number of consecutive days to show (default: 1)")
    parser.add_argument("--nighttransit", action="store_true", default=False,
                        help="Show next night transit for each planet")
    parser.add_argument("--eclipses",      action="store_true", default=False,
                        help="Show next partial and total lunar/solar eclipses")
    parser.add_argument("--behenian",      action="store_true", default=False,
                        help="Show Behenian fixed star aspects (planets within 20 deg)")
    parser.add_argument("--brightest",     action="store_true", default=False,
                        help="Show brightest named stars and planetary conjunctions")
    parser.add_argument("--equinoxes",      action="store_true", default=False,
                        help="Show next equinoxes and solstices with solar noon and moon phase")
    parser.add_argument("--risings",        action="store_true", default=False,
                        help="Show risings, transits, and settings for planets and stars")
    parser.add_argument("--ingress",        action="store_true", default=False,
                        help="Show when each planet enters each zodiac sign and IAU constellation")
    parser.add_argument("--json",          action="store_true", default=False,
                        help="Output all requested reports as a single JSON object")
    args = parser.parse_args()

    # CLI args take priority over config file
    lat    = args.lat      if args.lat      is not None else cfg_lat
    lon    = args.lon      if args.lon      is not None else cfg_lon
    tz_str = args.timezone if args.timezone is not None else cfg_tz_str

    try:
        tz = ZoneInfo(tz_str)
    except Exception:
        print(f"Error: unknown timezone '{tz_str}'. Use IANA names like 'America/Los_Angeles'.", file=sys.stderr)
        sys.exit(1)

    if args.date:
        try:
            start_date = datetime.date.fromisoformat(args.date)
        except ValueError:
            print("Error: date must be YYYY-MM-DD format.", file=sys.stderr)
            sys.exit(1)
    else:
        start_date = datetime.date.today()

    print("Loading ephemeris (downloads de421.bsp on first run, ~17MB)...", file=sys.stderr)
    eph, ts = load_ephemeris()

    if args.json:
        output_json(args, eph, ts, start_date, lat, lon, tz)
        return

    for i in range(args.days):
        d = start_date + datetime.timedelta(days=i)
        print_report(eph, ts, d, lat, lon, tz)
        if args.behenian:
            print_behenian_report(eph, ts, d, lat, lon, tz)
        if args.brightest:
            print_brightest_report(eph, ts, d, lat, lon, tz)
        if args.risings:
            print_zodiac_risings_report(eph, ts, d, lat, lon, tz)
            print_risings_report(eph, ts, d, lat, lon, tz,
                                 include_behenian=args.behenian,
                                 include_brightest=args.brightest)
        if args.nighttransit:
            print_night_transit_report(eph, ts, d, lat, lon, tz)
            if args.behenian:
                print_behenian_night_report(eph, ts, d, lat, lon, tz)

    if args.eclipses:
        print_eclipse_report(eph, ts, start_date, lat, lon, tz)

    if args.equinoxes:
        print_equinox_report(eph, ts, start_date, lat, lon, tz)

    if args.ingress:
        print_ingress_report(eph, ts, start_date, lat, lon, tz)

if __name__ == "__main__":
    main()
