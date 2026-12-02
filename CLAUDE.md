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
python3 astro_magick.py --ingress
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
  INGRESS_PLANETS / INGRESS_HORIZON_DAYS / INGRESS_STEP_DAYS
                      --ingress: bodies, per-body search window (days), sampling step (days)
  APPROACH_HALF_WINDOW_DAYS / APPROACH_STEP_DAYS
                      closing/widening search: {"fast": Moon pairs, "slow": all others}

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
  --ingress       When each planet enters each zodiac sign and IAU constellation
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
JSON fields: body_a, body_b, separation_deg, aspect, tight (bool, ≤ 3°), approach.

### Closing / widening and closest approach

Every listed aspect gets a second line in the daily table:

    closing: exact Mon Nov 24 06:37 (in 4.1 days); true offset 1.5 deg
    widening: closest Sat Nov 22 09:10 (2.4 days ago), 1.3 deg from exact; true offset 1.5 deg

  trend           "closing" if |offset from exact| is shrinking at local noon, else "widening"
  exact / closest "exact" when the minimum offset is under 0.05 deg; otherwise "closest"
                  plus that offset (a retrograde near miss never reaches exact)
  time            closing -> the coming minimum; widening -> the minimum that has just
                  passed (shown as "ago")
  true offset     actual on-sky distance from exact at that moment (includes latitude).
                  The table's own "deg from exact" is ecliptic-longitude only.

Implementation:
  aspect_approach()        builds a vectorised offset d(t) = wrapped(lonA - lonB - target)
                           (target 0 for conj, 180 for opp) with the SAME topocentric
                           observer and ecliptic_frame as get_body_position(), so the
                           numbers agree with the table; then calls find_closest_approach()
  find_closest_approach()  pure (takes a callable). Samples +/- half-window, walks FORWARD
                           when closing or BACKWARD when widening to the first local
                           minimum of |d|, then refines with five rounds of 101-point grids
  Window / step            Moon pairs +/-6 d at 2 h; everything else +/-400 d at 0.25 d
                           (slow pairs such as Jupiter/Saturn take months)
  format_approach() / _fmt_days_rel()   text formatting
  If no minimum lies inside the window the line says so. If the window leaves DE421
  coverage (near 1900 / 2053) aspect_approach() returns None: the line is omitted and
  the JSON "approach" is null.
  Moon pairs are topocentric, so their times are location-specific (unlike --ingress).

JSON: "approach": {trend, closest_local, days_from_noon (signed), min_from_exact_deg,
true_offset_deg, search_half_window_days}.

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

## PLANETARY INGRESSES  (--ingress)

Printed once (like --eclipses / --equinoxes), not per --days. One block per body
(Sun, Moon, Mercury, Venus, Mars, Jupiter, Saturn). Left list = the 12 tropical
signs; right list = the 13 IAU ecliptic constellations (Ophiuchus included, Pisces
merged into one region).

Columns: SIGN | ENTERS | CONSTELLATION | ENTERS

Row order (each list):
  first row    the region the body is in at local noon of --date, "(current)"
  middle rows  every other region, in the order the body first ENTERS it
  last row     the same region as the first row: when the body RETURNS to it, i.e. its
               first entry after it has been through every other region

  Rx   entered by moving backwards across the boundary (retrograde)
  ---  no entry inside the search window

A brief retrograde dip out of the current region and back does NOT count as the
return, so the last row is normally about one full circuit away (Sun ~1 year,
Saturn ~29.5 years). Saturn's last rows are usually "---" because its circuit runs
past the end of DE421.

### Method
- Geocentric apparent ecliptic longitude (_geocentric_lon_fn), NOT the topocentric
  longitude used elsewhere, so times are identical for every location (--lat/--lon are
  ignored). Moon times can differ by an hour or two from where the positions table
  flips the Moon's sign.
- find_region_ingresses(lon_fn, tt0, tt1, step, regions) is pure (takes a longitude
  callable). It samples the longitude, detects boundary crossings by a sign change of
  the wrapped offset, keeps the first crossing into each region, and refines all of them
  at once with a vectorised bisection (30 iterations). Returns
  (current_index, entries, reentry).
- Region lists: _ingress_sign_regions() from ZODIAC; _ingress_constellation_regions()
  drops the leading 0-degree Pisces entry of IAU_ECL_BOUNDARIES (0 deg is not a real
  boundary).
- INGRESS_HORIZON_DAYS must cover a FULL circuit plus slack for each planet's swing
  about its mean motion (Mercury up to 28 deg and Venus up to 47 deg from the Sun,
  Jupiter/Saturn parallax loops):
      Moon 33, Sun 370, Mercury 430, Venus 470, Mars 900, Jupiter 4600, Saturn 11200
  All are capped at 2053-10-01 (DE421 limit).
- INGRESS_STEP_DAYS keeps each step well below the time needed to cross the narrowest
  region (Scorpius, 6.6 deg): Moon 1/12, Mercury 0.25, Venus/Mars 0.5, others 1.0.
- A start date past the DE421 limit prints a message instead of failing.

JSON: out["ingress"][body] = {longitude_deg, searched_through, signs[], constellations[]};
each row is {name, current, reentry, enters (local ISO or null), retrograde}.

### Testing note
The crossing logic was verified against synthetic motion (direct, retrograde, 0/360 wrap,
loops about a boundary) and a randomized comparison with a brute-force scan.
_geocentric_lon_fn (the Skyfield part) has only been checked by reading, not run.
Good sanity check: the Sun's entries into Aries, Cancer, Libra and Capricornus should
match the --equinoxes times.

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
  entry["conjunctions"]    always — {body_a, body_b, separation_deg, aspect, tight, approach}
  entry["behenian"]        --behenian
  entry["brightest"]       --brightest
  entry["night_transit"]   --nighttransit
  entry["behenian_night"]  --behenian + --nighttransit
  entry["risings"]         --risings → {zodiac_risings, constellation_risings, star_risings?}

Top-level: out["eclipses"], out["equinoxes"], out["ingress"]

---

## Complete function list

  _bright_star_sun_sep()             Ecliptic lon separation between star and Sun
  _compute_events()                  Rise/transit/antitransit/set for any Star object
  _ecl_lon_to_star()                 Star at ecliptic lat=0 for given longitude
  _fmt_days_rel()                    Signed days -> 'in 2.1 days' / '5.0 hours ago'
  _fmt_local()                       Format UTC datetime as local time string
  _geocentric_lon_fn()               lon_fn(tt) -> geocentric apparent ecliptic longitude (--ingress)
  _get_night_info()                  Sunrise/sunset/night_window + sun_up_at closure
  _get_night_window_for_day()        Sunset→sunrise for one calendar day
  _ingress_constellation_regions()   [(name, start_lon)] for the 13 IAU regions (Pisces merged)
  _ingress_sign_regions()            [(name, start_lon)] for the 12 tropical signs
  _ingress_sort_key()                Current region first, then by entry time, then never-entered
  _print_risings_table()             Shared printer for all risings tables
  _star_rise_transit_set()           Thin wrapper calling _compute_events
  _sun_up_fn()                       Returns sun_up_at(dt_utc) closure
  _utc_in_night()                    Check if UTC datetime falls in night window
  _wrap180()                         Wrap degrees into [-180, 180)
  aspect_approach()                  Closing/widening + closest approach for one conj/opp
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
  build_ingress_json()               JSON for --ingress
  build_nighttransit_json()          JSON for --nighttransit
  build_risings_json()               JSON for --risings
  check_conjunctions()               4-tuple (a, b, sep, aspect) planet pairs
  check_eclipses()                   Same-day eclipse warning for daily header
  compute_ingresses()                Per-body sign/constellation entries + return row (--ingress)
  ecl_separation()                   Shortest ecliptic longitude arc (0–180°)
  find_closest_approach()            Pure: first minimum of |offset from exact| forward/backward
  find_conjunction_time()            Longitude-sampling conjunction datetime
  find_eclipses()                    Scan for lunar + solar eclipses
  find_events()                      Rise/transit/set/nadir with 48h arc-pairing
  find_next_night_peak()             Night peak dispatcher for planets
  find_next_night_peak_moon_phase()  Moon night peak for arbitrary elongation range
  find_next_night_transit_outer()    Bulk transit scan for Mars/Jupiter/Saturn
  find_next_seasons()                Next 4 seasonal turning points
  find_next_star_night_peak()        Night peak for a Behenian Star object
  find_next_star_night_transit()     Next nighttime transit for a Star object
  find_region_ingresses()            Pure: first entry into each ecliptic region + return
  find_star_night_peak()             Highest point within one night window
  find_star_transit()                Upper culmination within a time window
  fmt_dec()                          Format Dec as ±DD:MM:SS
  fmt_ra()                           Format RA as HH:MM:SS
  fmt_time()                         Format UTC datetime as local HH:MM
  format_approach()                  One-line text for an aspect_approach() result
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
  print_ingress_report()             --ingress tables
  print_night_transit_report()       --nighttransit planet table
  print_report()                     Daily positions table
  print_risings_report()             --risings star table
  print_zodiac_risings_report()      --risings zodiac + IAU constellation tables
  star_alt_at()                      Altitude of a Star object at given TT JD
  star_true_constellation()          True IAU constellation via load_constellation_map()
  zodiac_sign()                      Tropical sign from ecliptic longitude

---

## Not implemented: comets (design notes)

Agreed direction, nothing built yet. Only comets that are both documented and identified
(orbit solved, apparitions matched to it), period 1-5000 years:

  1P/Halley        ~76 y    every return recorded from 240 BC; next 2061-07-28
  109P/Swift-Tuttle ~133 y  69 BC and 188 AD identified; seen 1737, 1862, 1992; next 2126;
                            parent of the Perseids
  55P/Tempel-Tuttle ~33 y   1366, 1699, 1865-66, 1965, 1998; next ~2031; parent of the Leonids
  12P/Pons-Brooks  ~71.5 y  1385 and 1457 identified; 1812 naked eye; next 2095
  153P/Ikeya-Zhang ~366.5 y Hevelius's 1661 comet; next ~2362
  C/1811 F1        ~2,700-3,000 y  naked eye ~260 days
  C/1858 L1 Donati ~1,740 y
  C/1995 O1 Hale-Bopp ~2,530 y     previous visit computed, not observed

Excluded on purpose: lore-only comets with no solved orbit (Caesar's comet, 373/2 BC,
1577, 1680), the 12 BC "Star of Bethlehem" idea, and the Calixtus III story.

Plan: fixed allow-list of designations; orbits from the Minor Planet Center file via
skyfield.data.mpc (load_comets_dataframe / comet_orbit), with JPL SBDB as fallback;
lore in an editable file with a confidence tag per entry. Ephemeris limits: DE421
1900-2053 (covers Halley 1910/1986, Tempel-Tuttle 1965/1998/2031, Pons-Brooks 2024,
Hale-Bopp 1997, Ikeya-Zhang 2002); de440 1550-2650 (~115 MB) for 1811 / 1858; anything
earlier (Halley 1066, 12 BC) needs DE441 (several GB). Skyfield handles Julian-calendar
dates, so dates are not the obstacle. Magnitude forecasts for comets are unreliable.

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
  Ingress:      geocentric apparent longitude; 30-iteration vectorised bisection (sub-second)
  Aspect approach: topocentric longitude (matches the table); five-round grid refinement
                (sub-second); trend judged at local noon
