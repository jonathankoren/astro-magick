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

## Module-level constants

  CONFIG_PATH         pathlib.Path("astro_magick.cfg")
  DEFAULT_CONFIG      Default INI content written on first run
  ZODIAC              List of (name, start_lon, end_lon) for 12 tropical signs
  IAU_ECL_BOUNDARIES  List of (start_lon, name) for the 13 IAU ecliptic-crossing
                      constellations (including Ophiuchus, and Pisces listed twice:
                      once at 0° and once at 351.65° for the wrap-around segment)
  BEHENIAN_HIP        List of (name, HIP) for 16 Behenian stars
  BRIGHTEST_STARS     List of (name, HIP, ecl_lat_deg) for 76 bright named stars
  BRIGHTEST_ECL_LIMIT = 10.0°  — threshold for ° marker (planets reach up to ~8.5°)
  BRIGHTEST_WARN      = 20.0°  — show approaching within this longitude separation
  BRIGHTEST_ORB       =  6.0°  — "in orb" threshold
  BEHENIAN_ORB        =  6.0°  — Behenian in-orb threshold
  BEHENIAN_WARN       = 20.0°  — show Behenian approaching within this
  SKYFIELD_NAMES      Dict mapping planet names to Skyfield body strings
  PLANET_SYMBOLS      Dict mapping planet names to Unicode glyphs
  IAU_CONST_NAMES     Dict mapping 3-letter IAU abbreviations to full names (88)

Note: CONFIG_PATH and DEFAULT_CONFIG were previously inside the deleted
print_astronomical_report — they are now correctly at module level.

---

## Configuration file

`astro_magick.cfg` in the current directory. Created with defaults on first run.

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
  --nighttransit  Next night-time peak for each planet + Behenian peaks (if --behenian)
  --behenian      Behenian fixed star aspects; with --nighttransit adds peak table
  --brightest     Brightest named stars and planetary conjunctions
  --risings       Zodiac/constellation/star risings, transits, and settings
  --eclipses      Next partial and total lunar/solar eclipses (up to 2053)
  --equinoxes     Next equinoxes and solstices with solar noon and moon phase
  --json          All requested reports as a single JSON object to stdout

---

## POSITIONS table  (always printed)

Columns: BODY | SIGN | DEG | Rx | CONSTELLATION | RISE | TRANSIT | SET | ANTITRANSIT | NVIS | END

  SIGN           Tropical zodiac sign
  DEG            Degrees within sign (0.0–29.9)
  Rx             " Rx" if retrograde
  CONSTELLATION  IAU constellation + % (ecliptic-longitude-based, 13 constellations)
  RISE           Local rise time. "<HH:MM" = rose previous evening before midnight
  TRANSIT        [D] = Sun up, [N] = Sun down
  SET            May be next-day time for cross-midnight arcs
  NVIS/END       Night visibility (overlap of rise→set with sunset→sunrise)

Footer: "< before RISE = body rose previous evening (before local midnight)"

### find_events  (48h window, arc-pairing)

Rise/set: 48h window (prev-day noon → next-day noon) captures pre-midnight rises
(e.g. Full Moon rising near sunset). Transit: strict 24h window.
Arc-pairing: last rise ≤ transit, first set > transit.

### Night visibility cases

  Rose before midnight, sets after sunrise  → NVIS = sunset,    END = set or sunrise
  Rises after sunset, sets after sunrise    → NVIS = rise,      END = sunrise
  Rises and sets within night               → NVIS = rise,      END = set
  Rises and sets during day                 → NVIS = ----,      END = ----

---

## CONJUNCTIONS & OPPOSITIONS  (in main positions table)

check_conjunctions() returns 4-tuples: (body_a, body_b, separation_deg, aspect)
  aspect = "conj" (within threshold of 0°) or "opp" (within threshold of 180°)
  separation_deg = degrees from exact
JSON fields: body_a, body_b, separation_deg, aspect, tight (bool, ≤ 3°).

---

## Star position columns  (SIGN / CONSTELLATION / CONST SIGN)

All star tables show three position columns:

  SIGN          Tropical zodiac sign from ecliptic longitude
  CONSTELLATION True IAU constellation via load_constellation_map() (2D RA/Dec)
  CONST SIGN    Zodiac-style sign from the star's ecliptic longitude

Example — Sirius: SIGN=Cancer, CONSTELLATION=Canis Major, CONST SIGN=Gemini.

star_true_constellation() uses Skyfield's load_constellation_map() (IAU 2D
boundary data, B1875 epoch). Cached in _CONSTELLATION_AT after first call.

CRITICAL: astronomical_constellation() (ecliptic-longitude-only) is for the
planet CONSTELLATION column ONLY. Never use it for star constellation lookup.

---

## ° marker (near-ecliptic stars)

Stars with |ecliptic latitude| ≤ BRIGHTEST_ECL_LIMIT (10°) are marked with °
in their name column across all star tables. Planets reach up to ~8.5° from
the ecliptic (Venus), so 10° is the correct threshold for "planets can pass nearby."
The 6° orb is a separate concept (how close counts as "in orb") and is NOT
what the ° marker represents.

---

## NEXT NIGHT PEAK table  (--nighttransit)

Runs once per day. Columns: BODY | DATE | TIME | SIGN | DEG | CONSTELLATION | TYPE

  transit     Meridian crossing falls within night window
  night peak  Transit is daytime; shown is highest altitude during darkness

Moon generates 3 rows: Moon (any phase), Full Moon (165–195°), New Moon (345–15°).

---

## BEHENIAN FIXED STARS  (--behenian)

### Daily aspects table

Column order (matches Brightest): STAR | SIGN | CONSTELLATION | CONST SIGN | PLANET | SEP | STATUS | APPROACH | VISIBLE

All 16 Behenian stars get ° suffix (all are near the ecliptic by selection).
Shows planets within 20° ecliptic longitude AND approaching. Moving-away dropped.
  STATUS    "IN ORB  <6 deg" or "approaching"
  APPROACH  Skyfield-computed local datetime of closest longitudinal approach

Conjunction detection uses ecliptic longitude separation (not true angular).
Sampling: every 6h across 366 days → global minimum → ternary refine (60 iter, ±2 days).

### Behenian star catalog  (16 stars, all HIP numbers)

  Algol HIP14576  Alcyone HIP17702  Aldebaran HIP21421  Capella HIP24608
  Sirius HIP32349  Procyon HIP37279  Regulus HIP49669  Alkaid HIP67301
  Algorab HIP59803  Spica HIP65474  Arcturus HIP69673  Alphecca HIP76267
  Antares HIP80763  Vega HIP91262  Deneb Algedi HIP107556  Fomalhaut HIP113368

---

## BEHENIAN STARS NIGHT PEAK table  (--behenian --nighttransit)

Columns: STAR | DATE | TIME | TYPE | NEXT NIGHT TRANSIT | CONJ

  TYPE               "transit" or "night peak"
  NEXT NIGHT TRANSIT Next date+time meridian crossing falls in darkness (2yr scan)
  CONJ               Planet within 6° ecliptic longitude at peak time

---

## BRIGHTEST STARS  (--brightest)

76 named stars from Hipparcos. Runs once per day.
Column order: STAR | SIGN | CONSTELLATION | CONST SIGN | PLANET | ANG SEP | LON SEP | STATUS | APPROACH | VISIBLE

  °        Near-ecliptic star (|β| ≤ 10°); planets can pass nearby
  ANG SEP  True on-sky angular separation (accounts for latitude)
  LON SEP  Ecliptic longitude separation only
  ORB      ANG SEP ≤ 6° — real physical conjunction
  LONG ORB LON SEP ≤ 6° but ANG SEP > 6° — same degree, not physically close

Stars with no planet within 20° longitude omitted entirely.
_BRIGHTEST_STAR_CACHE and _HIP_DF_CACHE shared with Behenian (loaded once).

---

## RISINGS & SETTINGS  (--risings)

Columns (all tables): BODY | RISE | TRANSIT | SET | ANTITRANS | NVIS | END

  RISE      Leading boundary (sign/constellation) or star crosses horizon
  TRANSIT   Midpoint or star culminates; [D]/[N] day/night tag
  SET       Trailing boundary or star sets
  ANTITRANS Lowest point (~11h58m02s after transit, found by altitude minimum)
  NVIS/END  Night visibility overlap with sunset→sunrise
  °         Star within 10° of ecliptic (near-ecliptic marker)
  *         Behenian fixed star

Always prints two tables; star table only when --behenian or --brightest active.

### Table 1: ZODIAC SIGN RISINGS (tropical / astrological)

12 equal 30° signs. RISE = leading boundary (sign_start°), TRANSIT = midpoint
(sign_start + 15°), SET = trailing boundary. Uses _ecl_lon_to_star().

### Table 2: IAU CONSTELLATION RISINGS (astronomical)

13 IAU constellations (Ophiuchus included between Scorpius and Sagittarius).
Pisces is merged from its two segments (351.65°→360° and 0°→28.687°) into one
row: RISE at 351.65°, TRANSIT at ~10.2° (midpoint of the full span), SET at 28.687°.
The first Pisces entry (0°) in IAU_ECL_BOUNDARIES is skipped; the second (351.65°)
generates the merged row.

### Table 3: STAR RISINGS & SETTINGS

Only printed when --behenian or --brightest active. 48h rise/set window.
Deduplicates when both flags active. Near-ecliptic stars get °; Behenian get *.

### Risings helper functions

  _ecl_lon_to_star(lon)          Star at ecliptic lat=0 for given longitude
  _compute_events(star, ...)     Rise/transit/antitransit/set for any Star object
  _print_risings_table(...)      Shared printer; extra_footer=() for optional notes
  _get_night_info(...)           Sunrise/sunset/night_window + sun_up_at closure
  _sun_up_fn(...)                Returns sun_up_at(dt_utc) closure
  _star_rise_transit_set(...)    Thin wrapper calling _compute_events

---

## EQUINOXES & SOLSTICES  (--equinoxes)

Columns: EVENT | DATE | TIME | NOON | MOON PHASE | ILLUM

Uses almanac.seasons() via find_discrete. Scans up to 3 years forward.
JSON: out["equinoxes"] — list of 4 dicts.

---

## --eclipses

Solar: almanac.moon_phases() finds every new moon precisely. Topocentric ternary
search ±2 days. < 0.3° = Total/Annular, < 1.5° = Partial.
Lunar: skyfield.eclipselib.lunar_eclipses().

---

## --json output

Per-day in out["almanac"] (one entry per --days):

  entry["planets"]         always
  entry["conjunctions"]    always — {body_a, body_b, separation_deg, aspect, tight}
  entry["behenian"]        --behenian
  entry["brightest"]       --brightest
  entry["night_transit"]   --nighttransit
  entry["behenian_night"]  --behenian + --nighttransit
  entry["risings"]         --risings → {zodiac_risings, constellation_risings, star_risings?}

Top-level: out["eclipses"], out["equinoxes"]

---

## Complete function list

  _bright_star_sun_sep()             Ecliptic lon separation between star and Sun
  _compute_events()                  Rise/transit/antitransit/set for any Star object
  _ecl_lon_to_star()                 Star at ecliptic lat=0 for given longitude
  _fmt_local()                       Format UTC datetime as local time string
  _get_night_info()                  Sunrise/sunset/night_window + sun_up_at closure
  _get_night_window_for_day()        Sunset→sunrise for one calendar day
  _print_risings_table()             Shared printer for all risings tables
  _star_rise_transit_set()           Thin wrapper calling _compute_events
  _sun_up_fn()                       Returns sun_up_at(dt_utc) closure
  _utc_in_night()                    Check if UTC datetime falls in night window
  astronomical_constellation()       Ecliptic-lon IAU boundary → (name, pct)
                                     Planet CONSTELLATION column ONLY
  behenian_aspects()                 Planet→star lon aspects; drops moving-away rows
  behenian_ecl_lon()                 Ecliptic lon of a Star object at time t
  brightest_aspects()                Stub (logic inline in print_brightest_report)
  build_behenian_json()              JSON for --behenian
  build_behenian_night_json()        JSON for --behenian --nighttransit
  build_brightest_json()             JSON for --brightest
  build_daily_json()                 JSON for one day's almanac entry
  build_eclipses_json()              JSON for --eclipses
  build_equinox_json()               JSON for --equinoxes
  build_nighttransit_json()          JSON for --nighttransit
  build_risings_json()               JSON for --risings
  check_conjunctions()               4-tuple (a, b, sep, aspect) planet pairs
  check_eclipses()                   Same-day eclipse warning for daily header
  ecl_separation()                   Shortest ecliptic longitude arc (0–180°)
  find_conjunction_time()            Longitude-sampling conjunction datetime
  find_eclipses()                    Scan for lunar + solar eclipses
  find_events()                      Rise/transit/set/nadir with 48h arc-pairing
  find_next_night_peak()             Night peak dispatcher for planets
  find_next_night_peak_moon_phase()  Moon night peak for arbitrary elongation range
  find_next_night_transit_outer()    Bulk transit scan for Mars/Jupiter/Saturn
  find_next_seasons()                Next 4 seasonal turning points
  find_next_star_night_peak()        Night peak for a Behenian Star object
  find_next_star_night_transit()     Next nighttime transit for a Star object
  find_star_night_peak()             Highest point within one night window
  find_star_transit()                Upper culmination within a time window
  fmt_dec()                          Format Dec as ±DD:MM:SS
  fmt_ra()                           Format RA as HH:MM:SS
  fmt_time()                         Format UTC datetime as local HH:MM
  get_behenian_stars()               Load/cache 16 Hipparcos Star objects
  get_body_position()                Ecliptic lon, RA, Dec at given time
  get_brightest_stars()              Load/cache 76 Hipparcos Star objects
  get_moon_phase()                   Phase name + illumination %
  is_retrograde()                    Detect retrograde by sampling ecl lon ±6h
  load_config()                      Read astro_magick.cfg, create if missing
  load_ephemeris()                   Load DE421, download if missing
  main()                             CLI entry point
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
  print_risings_report()             --risings star table
  print_zodiac_risings_report()      --risings zodiac + IAU constellation tables
  star_alt_at()                      Altitude of a Star object at given TT JD
  star_true_constellation()          True IAU constellation via load_constellation_map()
  zodiac_sign()                      Tropical sign from ecliptic longitude

---

## Accuracy notes

  Positions:    ~arcsecond (DE421 + Skyfield apparent place)
  Fixed stars:  Hipparcos proper-motion propagation to epoch
  Rise/set:     Sun -0.8333°, Moon +0.125°, Planets/stars -0.5667° horizon correction
  Retrograde:   ±6h finite difference on ecliptic longitude
  Eclipses:     Topocentric < 0.3° = total/annular; < 1.5° = partial
  Conjunction:  6h longitude sampling + 60-iter ternary refine (366-day scan)
  Arc pairing:  Transit (24h) → last-rise-before / first-set-after (48h window)
  Antitransit:  transit + 11h58m02s estimate, refined by altitude minimum sampling
  Seasons:      almanac.seasons() via find_discrete
  Star const.:  load_constellation_map() — IAU 2D boundaries (B1875 epoch)
  Prev-day rise: shown with < prefix; body rose before local midnight
  ° marker:     |ecliptic lat| ≤ 10° (Venus reaches ~8.5°, so 10° gives safe margin)
