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
python3 astro_magick.py --risings
python3 astro_magick.py --risings --behenian --brightest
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

---

## Configuration file

`astro_magick.cfg` — created with defaults on first run if absent.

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
  --risings       Zodiac/constellation/star risings, transits, and settings
  --eclipses      Next partial and total lunar/solar eclipses (up to 2053)
  --equinoxes     Next equinoxes and solstices with solar noon and moon phase
  --json          All requested reports as a single JSON object to stdout

All status/error messages go to stderr; stdout is clean for piping.
There is no --astronomical flag; IAU constellation data is in the main table.

---

## POSITIONS table  (always printed)

Columns: BODY | SIGN | DEG | Rx | CONSTELLATION | RISE | TRANSIT | SET | ANTITRANSIT | NVIS | END

  SIGN           Tropical zodiac sign
  DEG            Degrees within sign (0.0–29.9)
  Rx             " Rx" if retrograde
  CONSTELLATION  IAU constellation + % through it (ecliptic-longitude-based)
  TRANSIT        [D] = Sun up, [N] = Sun down
  NVIS/END       Night visibility window (overlap of rise→set with sunset→sunrise)

SET may show a next-day time when the planet's arc crosses midnight.

### find_events arc-pairing

Uses a 36h rise/set window. Finds today's transit first (24h), then selects
last rise before transit and first set after transit to pair the correct arc.

### Night visibility cases

  Rises during day, sets after midnight  → NVIS = sunset,    END = set time
  Rises after sunset, sets after sunrise → NVIS = rise time, END = sunrise
  Rises and sets entirely within night   → NVIS = rise time, END = set time
  Rises and sets during day              → NVIS = ----,      END = ----

---

## CONJUNCTIONS & OPPOSITIONS

`check_conjunctions()` returns `(a, b, separation_deg, aspect)` 4-tuples.

  conj  within threshold of 0° separation
  opp   within threshold of 180° separation

Separation is degrees from exact. Footer label: "CONJUNCTIONS & OPPOSITIONS".

---

## Three star column types

All star tables show three position columns per star:

  SIGN        Tropical zodiac sign from ecliptic longitude
  CONSTELLATION  True IAU constellation via load_constellation_map() (2D RA/Dec)
  CONST SIGN  Zodiac-style sign from ecliptic longitude (same degree as SIGN,
              but named separately to distinguish from the true constellation)

Example — Sirius: SIGN=Cancer, CONSTELLATION=Canis Major, CONST SIGN=Gemini.

### star_true_constellation()

Uses Skyfield's `load_constellation_map()` (IAU 2D boundary data, B1875 epoch)
with `position_of_radec()`. Returns full name e.g. "Canis Major".
Cached in `_CONSTELLATION_AT` after first call.
Full abbreviation→name map in `IAU_CONST_NAMES` (88 constellations).

---

## NEXT NIGHT PEAK table  (--nighttransit)

Runs once per day. Columns: BODY | DATE | TIME | SIGN | DEG | CONSTELLATION | TYPE

  transit     Meridian crossing falls within the night window
  night peak  Transit is in daytime; shown value is highest point during darkness

Moon generates 3 rows: Moon (any phase), Full Moon (165–195°), New Moon (345–15°).

---

## BEHENIAN FIXED STARS  (--behenian)

### Daily aspects table

Columns: PLANET | STAR | SIGN | CONSTELLATION | CONST SIGN | SEP | STATUS | APPROACH | VISIBLE

Shows planets within 20° ecliptic longitude of a Behenian star AND approaching.
Moving-away rows dropped. STATUS: "IN ORB <6 deg" or "approaching".

### Conjunction time algorithm  (`find_conjunction_time`)

Uses ecliptic longitude separation (not true angular). Samples every 6 hours
across 366-day window, finds global minimum, ternary-refines (60 iter, ±2 days).
Returns None if planet is moving away → row dropped.

### Star catalog  (16 stars)

  Algol         HIP 14576   Alcyone       HIP 17702   Aldebaran     HIP 21421
  Capella       HIP 24608   Sirius        HIP 32349   Procyon       HIP 37279
  Regulus       HIP 49669   Alkaid        HIP 67301   Algorab       HIP 59803
  Spica         HIP 65474   Arcturus      HIP 69673   Alphecca      HIP 76267
  Antares       HIP 80763   Vega          HIP 91262   Deneb Algedi  HIP 107556
  Fomalhaut     HIP 113368

---

## BEHENIAN STARS NIGHT PEAK table  (--behenian --nighttransit)

Columns: STAR | DATE | TIME | TYPE | NEXT NIGHT TRANSIT | CONJ

---

## BRIGHTEST STARS  (--brightest)

76 named stars from Hipparcos, sorted by brightness. Runs once per day.

Columns: STAR | SIGN | CONSTELLATION | CONST SIGN | PLANET | ANG SEP | LON SEP | STATUS | APPROACH | VISIBLE

  ANG SEP   True on-sky angular separation
  LON SEP   Ecliptic longitude separation only
  ORB       Within 6° by true angular separation (real conjunction)
  LONG ORB  Within 6° by longitude only (planet on same degree, not physically close)

Stars with no planet within 20° longitude are omitted entirely.
Filtering uses longitude; status uses angular for ORB vs LONG ORB distinction.

### Star catalog

`BRIGHTEST_STARS` list: `(name, HIP, ecl_lat_deg)` for 76 stars.
`BRIGHTEST_ECL_LIMIT = 10.0` — stars with |ecl_lat| > 10° cannot have true angular
conjunction but still appear when a planet crosses their longitude (LONG ORB).
Cached in `_BRIGHTEST_STAR_CACHE`; shares `_HIP_DF_CACHE` with Behenian.

---

## RISINGS & SETTINGS  (--risings)

Always prints two tables; star table only when --behenian or --brightest also given.

### Columns (all three tables)

  BODY       Sign/constellation/star name
  RISE       When leading boundary (or star) crosses the horizon
  TRANSIT    When midpoint (or star) culminates; [D]=day [N]=night tag
  SET        When trailing boundary (or star) sets
  ANTITRANS  Lowest point (~11h58m after transit)
  NVIS/END   Night visibility (overlap with sunset→sunrise)

### Table 1: ZODIAC SIGN RISINGS (tropical / astrological)

12 equal 30° signs. RISE = leading boundary ecliptic point rises; TRANSIT =
midpoint (sign + 15°) culminates; SET = trailing boundary sets.
Ecliptic points converted to J2000 RA/Dec via `_ecl_lon_to_star()`.

### Table 2: IAU CONSTELLATION RISINGS (astronomical)

13 unequal IAU boundaries including Ophiuchus. Same logic, using IAU boundary
longitudes from `IAU_ECL_BOUNDARIES`.

### Table 3: STAR RISINGS & SETTINGS

Only printed when --behenian or --brightest is active. Uses 48h rise/set window
(prev-day noon → next-day noon) to capture pre-midnight rises. Arc-paired
against upper transit. Antitransit found by sampling altitude in ±2h window
around upper_transit + 11h58m02s (half sidereal day).

### Key helper functions for risings

  `_ecl_lon_to_star(lon)`        Star at ecliptic lat=0 for given longitude
  `_compute_events(star, ...)`   Rise/transit/antitransit/set for any Star object
  `_print_risings_table(...)`    Shared printer for all three tables
  `_get_night_info(...)`         Sunrise/sunset/night_window + sun_up_at closure
  `_sun_up_fn(...)`              Returns sun_up_at(dt_utc) closure

---

## EQUINOXES & SOLSTICES table  (--equinoxes)

Columns: EVENT | DATE | TIME | NOON | MOON PHASE | ILLUM

Uses `almanac.seasons()` via `find_discrete`. Scans up to 3 years forward.

---

## --eclipses table

Solar: uses `almanac.moon_phases()` to find every new moon (old find_discrete
step_days=25 missed ~96% of new moons). Topocentric ternary search ±2 days.
< 0.3° = Total/Annular,  < 1.5° = Partial.

---

## --json output

All per-day data in `out["almanac"]` — one entry per --days:

  entry["planets"]        always — positions, rise/set, conjunctions
  entry["behenian"]       --behenian — planet×star aspects
  entry["brightest"]      --brightest — star entries with planet aspects
  entry["night_transit"]  --nighttransit — next night peak per body
  entry["behenian_night"] --behenian + --nighttransit — star peak table
  entry["risings"]        --risings — zodiac_risings, constellation_risings,
                          star_risings (if --behenian or --brightest)

Top-level keys:

  out["almanac"]    always
  out["eclipses"]   --eclipses
  out["equinoxes"]  --equinoxes

### conjunction JSON

Each conjunction entry now has 4 fields: body_a, body_b, separation_deg, aspect
("conj" or "opp"), tight (bool, separation ≤ 3°).

---

## Alignment

Column widths in dicts (W, NW, BW, RW, EW, RW_risings) shared between header
and all rows via fmt_* closures. Key widths for long values:
  const=20 fits "Triangulum Australe" (19 chars)
  body=15 in risings tables fits "Kaus Australis" (14 chars)

---

## Key functions (alphabetical)

  _bright_star_sun_sep()             Ecliptic lon separation between star and Sun
  _compute_events()                  Rise/transit/antitransit/set for any Star object
  _ecl_lon_to_star()                 Star at ecliptic lat=0 for given longitude
  _fmt_local()                       Format UTC datetime as local time string
  _get_night_info()                  Sunrise/sunset/night_window + sun_up_at closure
  _get_night_window_for_day()        Sunset→sunrise helper for one calendar day
  _print_risings_table()             Shared printer for all three risings tables
  _star_rise_transit_set()           Wrapper calling _compute_events for Hipparcos stars
  _sun_up_fn()                       Returns sun_up_at(dt_utc) closure
  _utc_in_night()                    Check if UTC datetime falls in night window
  astronomical_constellation()       Ecliptic-lon IAU boundary → (name, pct)
                                     For planet CONSTELLATION column only —
                                     use star_true_constellation() for stars
  behenian_aspects()                 Planet→star lon aspects; drops moving-away rows
  behenian_ecl_lon()                 Ecliptic lon of a Star object at time t
  brightest_aspects()                (stub — logic inline in print_brightest_report)
  build_behenian_json()              JSON for --behenian daily aspects
  build_behenian_night_json()        JSON for --behenian --nighttransit star peaks
  build_brightest_json()             JSON for --brightest star aspects
  build_daily_json()                 JSON for one day's almanac entry
  build_eclipses_json()              JSON for --eclipses
  build_equinox_json()               JSON for --equinoxes (4 seasonal events)
  build_nighttransit_json()          JSON for --nighttransit (one day)
  build_risings_json()               JSON for --risings (zodiac + IAU + optional stars)
  check_conjunctions()               Planet pairs within threshold of conj (0°) or opp (180°)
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
  find_star_transit()                Upper culmination of a star within a time window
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
  print_risings_report()             --risings star table (Behenian/brightest only)
  print_zodiac_risings_report()      --risings zodiac sign + IAU constellation tables
  star_alt_at()                      Altitude of a Star object at given TT JD
  star_true_constellation()          True IAU constellation via load_constellation_map()
  zodiac_sign()                      Tropical sign from ecliptic longitude

Dead code (safe to remove):
  print_astronomical_report()        Superseded by merged POSITIONS table
  print_astronomical_night_report()  Superseded by merged NEXT NIGHT PEAK table
  build_astronomical_json()          Superseded
  build_astronomical_night_json()    Superseded

---

## Accuracy

  Positions:    ~arcsecond (DE421 + Skyfield apparent place)
  Fixed stars:  Hipparcos proper-motion propagation to epoch
  Rise/set:     Sun -0.8333°, Moon +0.125°, Planets/stars -0.5667°
  Retrograde:   ±6h finite difference on ecliptic longitude
  Eclipses:     Topocentric < 0.3° = total/annular; < 1.5° = partial
  Conjunction:  6h longitude sampling + 60-iter ternary refine
  Arc pairing:  Transit (24h) → last-rise-before / first-set-after (48h window)
  Antitransit:  upper_transit + 11h58m02s estimate, refined by altitude sampling
  Seasons:      almanac.seasons() via find_discrete
  Star const.:  load_constellation_map() — IAU 2D boundaries (B1875 epoch)
