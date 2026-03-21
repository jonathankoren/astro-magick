# CLAUDE.md — Astro Magick

Developer notes for `astro_magick.py`.

---

## Overview

Command-line astronomical almanac for magickal practice.
Powered by **Skyfield + JPL DE421 ephemeris** (~17 MB, downloaded on first run).
Behenian and brightest star data require the **Hipparcos catalog** (`hip_main.dat`,
~37 MB, downloaded on first `--behenian` or `--brightest` run).

```
python3 astro_magick.py
python3 astro_magick.py --date 2026-06-21
python3 astro_magick.py --lat 51.5074 --lon -0.1278 --timezone Europe/London
python3 astro_magick.py --days 7
python3 astro_magick.py --nighttransit
python3 astro_magick.py --behenian
python3 astro_magick.py --behenian --nighttransit
python3 astro_magick.py --brightest
python3 astro_magick.py --eclipses
python3 astro_magick.py --equinoxes
python3 astro_magick.py --json | jq .
```

---

## Dependencies

```
pip install skyfield
```

DE421 covers 1900–2053-10-09. Eclipse scan hard-stops at 2053-10-01.
For dates outside that range, switch to `de440.bsp` in `load_ephemeris()`.

---

## Configuration file

`astro_magick.cfg` is read from the current directory. Created with defaults
on first run if absent.

```ini
[location]
latitude  = 37.3382
longitude = -121.8863
name      = San Jose, CA

[time]
timezone = America/Los_Angeles
```

CLI flags `--lat`, `--lon`, `--timezone` override the config file.

---

## Command-line flags

  --lat           Latitude (decimal degrees, + = North)
  --lon           Longitude (decimal degrees, + = East)
  --timezone      IANA timezone name
  --date          Start date YYYY-MM-DD (default: today)
  --days N        Number of consecutive daily reports (default: 1)
  --nighttransit  Next night-time peak for each planet + Behenian star peaks (if --behenian)
  --behenian      Behenian fixed star aspects; with --nighttransit adds star peak table
  --brightest     Brightest named stars and planetary conjunctions
  --eclipses      Next partial and total lunar/solar eclipses (up to 2053)
  --equinoxes     Next equinoxes and solstices with solar noon and moon phase
  --json          All requested reports as a single JSON object to stdout

All status/error messages go to stderr; stdout is clean for piping.
There is no --astronomical flag; IAU constellation data is in the main table.

---

## POSITIONS table

Printed once per day (respects --days). Columns:

  BODY           Planet name
  SIGN           Tropical zodiac sign
  DEG            Degrees within sign (0.0–29.9)
  Rx             " Rx" if retrograde, else blank
  CONSTELLATION  IAU constellation + % through it (e.g. "Gemini 72%")
  RISE           Local time of horizon rise (today's arc)
  TRANSIT        Upper culmination. [D] = Sun up, [N] = Sun down
  SET            Local time of horizon set (same arc as RISE, may be next day)
  ANTITRANSIT    Lower culmination (nadir). [D]/[N] as above
  NVIS           Start of night visibility window
  END            End of night visibility window

Notes:
- CONSTELLATION uses ecliptic-longitude-based IAU boundary (zodiac band only)
- SET may show a time past midnight when the planet's arc crosses midnight
- Circumpolar bodies show `----` for RISE/SET
- All column content is pure ASCII; planet glyphs are non-padded decorative prefixes

### Night visibility (NVIS / END)

Computed by `planet_night_visibility()` as the overlap of the planet's
rise→set arc with the night window (sunset → next sunrise). Four cases:

  Planet rises during day, sets after midnight  → NVIS = sunset,    END = set time
  Planet rises after sunset, sets after sunrise → NVIS = rise time, END = sunrise
  Planet rises and sets entirely within night   → NVIS = rise time, END = set time
  Planet rises and sets during day              → NVIS = ----,      END = ----

### IAU ecliptic boundary data  (for planet CONSTELLATION column)

Source: David Asher, Human Orrery project (cantab.net), J2000 ecliptic longitudes.
The ecliptic crosses 13 constellations (Ophiuchus at 247.6–266.2°):

  Pisces        0.000      Aries        28.687     Taurus       53.417
  Gemini       90.140      Cancer      117.988     Leo         138.038
  Virgo       173.851      Libra       217.810     Scorpius    241.047
  Ophiuchus   247.638      Sagittarius 266.238     Capricornus 299.656
  Aquarius    327.488      Pisces      351.650 (resumes)

---

## Three constellation/sign columns (star tables)

All star tables (Behenian and Brightest) show three columns per star:

  SIGN        Tropical zodiac sign from the star's ecliptic longitude.
              E.g. Sirius at ecl lon ~104° → "Cancer"

  CONSTELLATION  True IAU constellation from 2D RA/Dec boundary lookup via
                 Skyfield's load_constellation_map(). Accounts for full sky
                 position, not just longitude band. E.g. Sirius → "Canis Major"

  CONST SIGN  The ecliptic-longitude-based zodiac "sign" — the same as SIGN,
              but labelled separately to distinguish the astrological degree
              from the true sky position. Useful when a star's longitude falls
              in one sign but its true constellation is something else entirely.
              E.g. Sirius: SIGN=Cancer, CONSTELLATION=Canis Major,
              CONST SIGN=Gemini (the ecliptic degree Sirius sits on)

### star_true_constellation()

Uses `load_constellation_map()` (Skyfield's official IAU 2D boundary data,
B1875 epoch) with `position_of_radec()`. Returns full name e.g. "Canis Major".
Result cached in `_CONSTELLATION_AT` after first call.
Full abbreviation→name map in `IAU_CONST_NAMES` dict (88 constellations).

---

## find_events

`find_events(eph, ts, name, date, observer, topos, tz)`

Returns `(rise_utc, culmination_utc, set_utc, nadir_utc, status)`.

### Search window and arc-pairing

Uses a **36-hour window** (local midnight → next-day noon) for rise/set so that
cross-midnight sets are always found. The window may find two sets for the same
body (e.g. Jupiter: yesterday's arc ends at 04:02, today's ends at 04:02 next day).

Solution:
1. Compute today's transit first using a strict **24h window**
2. Pick the **last rise at or before the transit** → `rise_utc`
3. Pick the **first set after the transit** → `set_utc`

Meridian transits (culmination/nadir) always use the 24h window.

---

## NEXT NIGHT PEAK table  (--nighttransit)

Runs once per day in the --days loop. Columns: BODY | DATE | TIME | SIGN | DEG | CONSTELLATION | TYPE

### Moon rows (3 per run)

  Moon       Next night any phase is visible (elongation 0–360°)
  Full Moon  Next Full Moon night (elongation 165–195°)
  New Moon   Next New Moon night (elongation 345–15°, wrapping)

### TYPE column

  transit     Meridian crossing falls within the night window
  night peak  Transit is in daytime; shown value is highest point during darkness

---

## CONJUNCTIONS & OPPOSITIONS

`check_conjunctions(positions, threshold=8.0)` returns planet pairs within
`threshold` degrees of exact conjunction (0°) or opposition (180°).

  conj  within threshold of 0° separation
  opp   within threshold of 180° separation

Separation shown is degrees from exact (not raw separation).

---

## BEHENIAN FIXED STARS  (--behenian)

### Daily aspects table

Columns: PLANET | STAR | SIGN | CONSTELLATION | CONST SIGN | SEP | STATUS | APPROACH | VISIBLE

Shows every planet within BEHENIAN_WARN (20°) of a Behenian star by ecliptic
longitude AND approaching (moving-away rows dropped).

  STATUS    "IN ORB  <6 deg" or "approaching"
  APPROACH  Local datetime of closest longitudinal approach (Skyfield-computed)
  VISIBLE   "night" if star > 15° from Sun; "solar glare" otherwise

### Conjunction time algorithm  (`find_conjunction_time`)

Uses ecliptic longitude separation (not true angular) matching the Behenian
tradition of longitude-based aspects. Previous find_discrete + 3° threshold
approach was wrong — replaced with:
1. Sample ecliptic lon separation every 6 hours across 366-day window
2. Find global minimum separation
3. If minimum ≥ current → planet moving away → return None → row dropped
4. Ternary-refine to ~second accuracy (60 iterations, ±2 days)

### Star catalog  (16 stars)

  Algol         HIP 14576   Beta Persei
  Alcyone       HIP 17702   Eta Tauri (Pleiades)
  Aldebaran     HIP 21421   Alpha Tauri
  Capella       HIP 24608   Alpha Aurigae
  Sirius        HIP 32349   Alpha Canis Majoris
  Procyon       HIP 37279   Alpha Canis Minoris
  Regulus       HIP 49669   Alpha Leonis
  Alkaid        HIP 67301   Eta Ursae Majoris
  Algorab       HIP 59803   Delta Corvi
  Spica         HIP 65474   Alpha Virginis
  Arcturus      HIP 69673   Alpha Bootis
  Alphecca      HIP 76267   Alpha Coronae Borealis
  Antares       HIP 80763   Alpha Scorpii
  Vega          HIP 91262   Alpha Lyrae
  Deneb Algedi  HIP 107556  Delta Capricorni
  Fomalhaut     HIP 113368  Alpha Piscis Austrini

---

## BEHENIAN STARS NIGHT PEAK table  (--behenian --nighttransit)

Columns: STAR | DATE | TIME | TYPE | NEXT NIGHT TRANSIT | CONJ

  TYPE               "transit" or "night peak"
  NEXT NIGHT TRANSIT Next date+time meridian crossing falls in darkness (2yr scan)
  CONJ               Planet within 6° ecliptic longitude of star at peak time

---

## BRIGHTEST STARS  (--brightest)

76 brightest named stars visible from the northern hemisphere, loaded from
Hipparcos catalog. Runs once per day in the --days loop.

Columns: STAR | SIGN | CONSTELLATION | CONST SIGN | PLANET | ANG SEP | LON SEP | STATUS | APPROACH | VISIBLE

  ANG SEP    True on-sky angular separation (accounts for ecliptic latitude)
  LON SEP    Ecliptic longitude separation only (ignores latitude)
  STATUS     ORB      = within 6° by true angular separation (real conjunction)
             LONG ORB = within 6° by longitude only (planet on same degree,
                        not physically close — common for high-latitude stars)
             approaching = closing in longitude; shows Skyfield approach date

Stars with no planet within 20° longitude are omitted entirely (no blank rows).
The `--------` sentinel is not used — every star can have a planet cross its longitude.

### Separation logic

Filtering uses LON SEP (longitude). Status priorities:
  1. ANG SEP ≤ 6° → ORB
  2. LON SEP ≤ 6° → LONG ORB
  3. Otherwise    → approaching (if longitude is decreasing) or omitted

`find_conjunction_time` is called for approaching rows and uses ecliptic
longitude separation (same as Behenian).

### Star catalog  (76 stars, selected from top ~100 by apparent magnitude)

Stars are sorted by brightness. The full list is in `BRIGHTEST_STARS` — each
entry is `(name, HIP, ecl_lat_deg)`. Stars with `|ecl_lat| > BRIGHTEST_ECL_LIMIT`
(10°) cannot have a true angular conjunction but still appear when a planet
crosses their longitude (STATUS = LONG ORB or approaching).

`_BRIGHTEST_STAR_CACHE` (module-level) caches the Skyfield Star objects.
Shares `_HIP_DF_CACHE` with `get_behenian_stars()` — catalog loaded once.

---

## EQUINOXES & SOLSTICES table  (--equinoxes)

Columns: EVENT | DATE | TIME | NOON | MOON PHASE | ILLUM

  EVENT   Spring Equinox / Summer Solstice / Autumnal Equinox / Winter Solstice
  TIME    Local time of exact astronomical event
  NOON    Local solar noon on that day
  ILLUM   Moon illumination % at local noon

Uses `almanac.seasons()` via `find_discrete`. Scans up to 3 years forward.
JSON key: `out["equinoxes"]` — list of 4 dicts.

---

## --eclipses table

Scans up to 2053-10-01 for lunar and solar eclipses.

Solar eclipse detection uses `almanac.moon_phases(eph)` to find every new moon
(the old `find_discrete` with `step_days=25` missed ~96% of new moons since the
sub-2° window is only ~1 day wide). For each new moon, ternary search finds the
topocentric minimum within ±2 days.
  < 0.3° = Total/Annular,  < 1.5° = Partial,  ≥ 1.5° = no eclipse here.

---

## --json output

  out["almanac"]              always; one entry per --days day
    entry["behenian"]         --behenian aspects for that day
    entry["night_transit"]    --nighttransit peaks scanning from that day
    entry["behenian_night"]   --behenian + --nighttransit star peaks from that day
  out["eclipses"]             --eclipses
  out["equinoxes"]            --equinoxes; list of 4 dicts

---

## Alignment

Column widths defined in dicts (W, NW, BW, RW, EW) shared between header and
all data rows via a single fmt_* closure. Key widths:
  Behenian: planet=8, star=13, sign=12, const=20, constsign=12, sep=8 ...
  Brightest: star=15, sign=12, const=20, constsign=12, planet=8, ang=8, lon=8 ...
  const=20 fits the longest constellation name "Triangulum Australe" (19 chars)

---

## Key functions

  astronomical_constellation()       Ecliptic-longitude IAU boundary → (name, pct)
                                     Used for planet CONSTELLATION column only.
                                     Do NOT use for star constellation — use
                                     star_true_constellation() instead.
  behenian_aspects()                 Planet→star lon aspects; drops moving-away rows
  behenian_ecl_lon()                 Ecliptic lon of a Star object at time t
  brightest_aspects()                Stub function (logic inline in print_brightest_report)
  build_behenian_json()              JSON for --behenian daily aspects
  build_behenian_night_json()        JSON for --behenian --nighttransit star peaks
  build_daily_json()                 JSON for one day's almanac entry
  build_eclipses_json()              JSON for --eclipses
  build_equinox_json()               JSON for --equinoxes (4 seasonal events)
  build_nighttransit_json()          JSON for --nighttransit (one day)
  check_conjunctions()               Planet pairs within threshold of conj or opp
  check_eclipses()                   Same-day eclipse warning for daily header
  ecl_separation()                   Shortest ecliptic longitude arc (0–180°)
  find_conjunction_time()            Longitude-sampling actual conjunction datetime
  find_eclipses()                    Scan for lunar + solar eclipses
  find_events()                      Rise, transit, set, nadir — with arc pairing
  find_next_night_peak()             Night peak dispatcher for planets
  find_next_night_peak_moon_phase()  Moon night peak for arbitrary elongation range
  find_next_night_transit_outer()    Bulk transit scan for Mars/Jupiter/Saturn
  find_next_seasons()                Next 4 seasonal turning points
  find_next_star_night_peak()        Night peak for a Behenian Star object
  find_next_star_night_transit()     Next nighttime transit for a Star object
  find_star_night_peak()             Highest point within one night window
  find_star_transit()                Meridian transit within a time window
  get_behenian_stars()               Load/cache 16 Hipparcos Star objects (Behenian)
  get_body_position()                Ecliptic lon, RA, Dec at given time
  get_brightest_stars()              Load/cache 76 Hipparcos Star objects (brightest)
  get_moon_phase()                   Phase name + illumination % from elongation
  is_retrograde()                    Detect retrograde by sampling ecl lon ±6h
  load_config()                      Read astro_magick.cfg, create if missing
  load_ephemeris()                   Load DE421, download if missing
  night_peak_altitude()              30-min sampling + ternary refinement
  night_window()                     Compute sunset → next-sunrise window
  output_json()                      Collect all reports into one JSON object
  planet_night_visibility()          Overlap of planet arc with night window
  print_behenian_night_report()      --behenian --nighttransit star peak table
  print_behenian_report()            --behenian daily aspects table
  print_brightest_report()           --brightest star aspects table
  print_eclipse_report()             --eclipses table
  print_equinox_report()             --equinoxes table
  print_night_transit_report()       --nighttransit planet table
  print_report()                     Daily positions table
  star_alt_at()                      Altitude of a Star object at given TT JD
  star_true_constellation()          True IAU constellation via load_constellation_map()
  zodiac_sign()                      Tropical sign from ecliptic longitude
  _bright_star_sun_sep()             Ecliptic separation between star and Sun
  _fmt_local()                       Format UTC datetime as local time string
  _get_night_window_for_day()        Sunset→sunrise helper for one calendar day
  _utc_in_night()                    Check if UTC datetime falls in night window

Dead code (safe to remove):
  print_astronomical_report()        Superseded by merged POSITIONS table
  print_astronomical_night_report()  Superseded by merged NEXT NIGHT PEAK table
  build_astronomical_json()          Superseded by merged JSON output
  build_astronomical_night_json()    Superseded by merged JSON output

---

## Accuracy

  Positions:    ~arcsecond level (DE421 + Skyfield apparent place)
  Fixed stars:  Hipparcos catalog positions propagated to epoch via proper motion
  Rise/set:     Sun -0.8333°, Moon +0.125°, Planets -0.5667° horizon corrections
  Retrograde:   ±6h finite difference on ecliptic longitude
  Eclipses:     Topocentric sep < 0.3° = total/annular; < 1.5° = partial
  Conjunction:  6h longitude sampling across 366-day window + 60-iter ternary refine
  Rise/set arc: Transit first (24h), then last-rise-before / first-set-after
  Seasons:      almanac.seasons() via find_discrete — accurate to the second
  Star const.:  load_constellation_map() — official IAU 2D boundaries (B1875 epoch)
