# Legacy scripts (first submission)

These are the scripts of the first submission, kept for transparency only.

- `main_01_halo_orbit_design.m` produced the three orbits of the first version.
  Its "Richardson" initial guess is not Richardson's approximation; it starts
  near the libration point with almost zero velocity. As a result the L1 and L3
  orbits it returns are **vertical Lyapunov orbits**, not halo orbits (the L2 one
  is a halo orbit). See Section 4.1 of the revised paper.
- `extract_paper_tables.m` printed the tables of the first version.

Do not use these for new work. The revised analysis is in `src/` and `functions/`.
