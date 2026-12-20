# Constellation config files

One JSON file = one constellation. The web viewer, the Python engine and the MATLAB engine all read the same format.

```jsonc
{
  "name": "My constellation",          // required; shown in menus
  "note": "free text",                 // optional
  "shells": [                          // required, 1+ shells
    // (a) Walker shell: planes x sats_per_plane, evenly spaced
    { "name": "A", "planes": 8, "sats_per_plane": 16, "altitude_km": 1400,
      "inclination_deg": 55,           // degrees, or "sso" for sun-synchronous (computed from altitude)
      "phasing": 3,                    // Walker F, default 1
      "raan_span_deg": 360,            // 360 = Walker delta (default), 180 = Walker star
      "raan_offset_deg": 0,            // optional
      "phase_offset_deg": 0,           // optional, in-plane phase offset
      "ltan_hours": [6, 10, 14],      // optional, one local time of ascending node per plane (overrides RAAN spacing)
      "plane_indices": [1, 3] },       // optional, keep only these 0-based planes (staged deployment; phasing still computed for all planes)
    // (b) explicit satellites (GEO / IGSO / anything irregular)
    { "name": "B", "altitude_km": 35786, "inclination_deg": 29,
      "satellites": [ { "raan_deg": 55, "arg_lat_deg": 0 },                    // circular satellite
                      { "raan_deg": 135, "eccentricity": 0.075, "arg_perigee_deg": 270, "mean_anomaly_deg": 0,   // eccentric (e.g. QZSS QZO)
                        "altitude_km": 35786, "inclination_deg": 41 } ] }       // altitude_km / inclination_deg override the shell values per satellite
  ]
}
```

Orbits are Keplerian with J2 secular drift of RAAN, argument of perigee and mean anomaly (circular unless a satellite has an `eccentricity`). Epoch = GMST 0, so at t=0 ECI and ECEF longitudes coincide: a satellite with argument of latitude 0 sits over longitude = RAAN (equator crossing), and a GEO satellite (inclination 0) over RAAN + arg_lat. For an inclined geosynchronous satellite the ground track crosses the equator (ascending) at longitude RAAN + arg_lat.
Start from [`_template.json`](_template.json).

* **Viewer:** TRISHELL, Vyomic 244, Xona 258, GPS and NavIC are built in. Add your own by dropping a file on the page (or the file button / `?config=<url>`); it joins the dropdown for that session.
* **Python:** `python python/scripts/run_config.py web/constellations/gps_24.json [more.json ...]`  (also `evaluate_constellation.py <file.json> 15`)
* **MATLAB:** `run_config('web/constellations/gps_24.json')`  (several files / a folder also work)
* Check a file: `python python/scripts/constellations.py validate file.json`

**One variant per system.** A system can have several descriptions (design / current / planned). They describe the same satellites, so the viewer accepts one per system and
`+` combinations in Python/MATLAB reject two variants of the same system. Optional top-level keys `"system"` and `"state"` (free text) let the viewer group your file with a built-in system.
