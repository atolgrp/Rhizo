# rhizo-diffusion: design rationale and results

Nov 25, 2026 · @Apostolos

rhizo-diffusion simulates how quorum-sensing signals spread through soil on irregular Voronoi cells: diffusion, reaction, sorption, and transport by moving water. Phases 1 to 5 of PLAN.md are built, and each passed its gate. Phase 6 moved the engine to 3D (branch phase6-3d). Its gate passed except for two items: the per-cell point-source check on the coarser graded mesh, and the memory needed by the largest Phase 7 mesh. All 7,365 checks pass, in about 2¼ minutes.

The design rests on one choice: every transport process is a two-point flux across a cell face, so mass is conserved cell by cell. Most other choices answer a problem met along the way, such as wrong geometry, time-step limits, splitting bias or water lost by the solver. Each problem is listed below with its fix and the measurement that shows the fix works.

The science result so far: water content, not sorption, sets signalling range, in all 12 cases tested. With biodegradation, the signalling network percolates near a water content of 0.24, and strong water flow turns most links one-way.

## At a glance

&#91;embedded content: architecture after Phase 6 · 5 grid builders (one of them 3D), 1 protocol, 4 physics modules, 4 analyses\]

Grids differ only in how they answer the protocol's questions. The physics never sees which grid it runs on, so Celia's column, the Voronoi slabs, GIS maps and the 3D root meshes share one solver. Going to 3D added a builder and three questions to the protocol (where a cell is, where its value is read, how many dimensions it has); the flux code did not change.

## The system in pictures

The pictures below show the physical system the simulator stands for, and how the model describes it. The two renders are illustrations. Their sand, water content and bacterial strains follow Gantner et al. (2006), the experiment Phase 7 must reproduce. The root radius is the scenario value of the Phase 6 cost table, and anything else drawn is marked as illustrative. The diagram and the mesh picture show the model itself.

### A root in sand

&#91;image: A root growing through sand at millimetre scale: grains, water films, bacterial patches on the root surface, and the signal around them, labelled\]

A root tip growing between quartz sand grains, at the scale of the Gantner et al. (2006) microcosm: coarse grains of 2–3.5 mm and fine grains of 0.6–1.2 mm, mixed 4 : 1 by mass. The root, 0.3 mm across, is thinner than the smallest grain and grows through the pores between grains; behind the elongation zone, root hairs reach into the pore space. The microcolonies on the root surface are drawn to scale, 12–28 µm across: red for the AHL producer *Pseudomonas putida* IsoF, green for sensor cells that have switched on. The calling distances Gantner et al. measured, up to 37 µm near the tip and 78 µm in the root-hair zone, are a fraction of the root's diameter, so a colony signals to its near neighbours on the root surface, not across the sand.

How it was made: grains were dropped and settled by a seeded packing simulation (Blender 5.3, rendered with Cycles), then those on the camera's sight lines to the root were removed so the root can be seen. Illustrative: the root's path, its hairs and the positions of the colonies. Pore water is not drawn at this scale; the next picture shows the water film on the root.

### The root surface, where signals are exchanged

&#91;image: The root surface at micrometre scale: epidermal cells, a root hair, the water film, a producer colony with its signal glow, and sensor cells switched on near it, labelled\]

A patch of root surface 420 µm long and 430 µm around (about half the root's circumference), near a root hair. Epidermal cells 45–95 µm long lie under a thin water film. A microcolony of 45 IsoF cells (red) releases AHL. The blue glow shows the AHL concentration in the film, and the bright ring marks where it falls to the sensor's threshold, about 20 nM (Gantner et al. 2006). Sensor cells inside the ring have switched on (green); those outside are still off (pale). A lone producer cell switches on no neighbour: in free water one cell gives about 0.02 nM at 5 µm, a thousandth of the threshold. The yellow line joins the farthest switched-on sensor to its nearest producer, 13.9 µm apart, within the distances Gantner et al. observed.

What is computed and what is drawn: nothing in this picture is a simulation result. The field is drawn as a sum of decaying profiles around each producer, scaled so that the threshold ring lies 50 µm from the colony, inside the observed range; computing that field, and the ring's real radius, is the Phase 7 gate. The film thickness (1.2–3.6 µm, thickest in the grooves between cells), the cell size (2 × 0.8 µm rods) and the root hair are drawn for legibility.

### What happens to a signal molecule

&#91;embedded content: the model's account of one AHL molecule · terms and values of AHL-LITERATURE-PARAMETERS, src/signalling.lisp\]

Each arrow is a term of the model, drawn with the parameter values of the AHL set and their sources (`AHL-LITERATURE-PARAMETERS`, `src/signalling.lisp`). Amounts are kept per litre of soil, so drying changes no amount but raises the pore-water concentration that cells respond to. Only dissolved AHL is hydrolysed or degraded, so sorption delays the steady state without changing it. The receiver threshold differs between the sensor strain (about 20 nM, Gantner et al. 2006) and the model's default (70 nM, set equal to IsoF's own autoinduction threshold). Phase 7 replaces the default with the sensor's measured value.

### Length and time scales

&#91;embedded content: typed from the sources named on hover · Gantner et al. 2006, Fekete et al. 2010, Hense et al. 2012, the Phase 5–6 gate scripts\]

Cells sense each other over 4–78 µm (Gantner et al. 2006), at most about an eighth of the smallest sand grain. At that scale the sand is not a continuum, which is why Phase 7 models the water film on the root surface explicitly. Diffusion across a calling distance takes seconds in free water, while the sensor responds within 0.5–3 h and AHL hydrolyses with a half-life of 125 h, so the field around a colony is close to steady whenever the sensor reads it. The 2D slab model spreads signals over 200–700 µm, about ten times the observed distances; that gap is why 3D came forward as Phase 6.

### The model's mesh around a root

&#91;image: The simulator's 3D Voronoi mesh around a root, cut open along its axis: small cells at the conforming root surface grow larger with distance, coloured by steady exudate concentration, labelled\]

This is the simulator's own 3D mesh around a root, cut open along the root's axis. Every face drawn is a face of a cell the solver uses, coloured by that cell's value in a steady exudation run. It is the test problem of gate check 2b, on a block 6 R wide and 3.6 R deep, where R is the root radius: 16,585 cells, 5,518 of them inside the root. The root surface is a layer of faces between mirrored pairs of seeds 0.1 R apart. Soil cells grow by 0.15 R for each R of distance from the root, up to 0.45 R. That is steeper than in the gate (0.05–0.1), so that the grading shows in a small block. The seeds were relaxed by 10 density-weighted Lloyd iterations before the surface was conformed (Phase 6, below). Exudate enters the soil through the surface faces at a fixed flux and decays over 1.5 R; the root's interior cells are walled off from it. The colour is the concentration on a log scale: 0.72 of the highest at about 1.3 R from the axis, and 0.37 at about 2.7 R.

What it shows is where the resolution goes. The field changes fastest at the root surface, so cells are smallest there; farther out the field is flatter, and large cells lose little accuracy. Phase 7 meshes use the same construction at 2–4 µm on a 150 µm root, 4–7 times finer relative to the root than drawn here, which is why they reach 150,000–565,000 cells (Phase 6, Cost). The block's walls let nothing through, so the field drawn is raised by reflections: next to the root it is about 7.5% above the free-space value. Gate check 2b uses a block 18 R wide, where the walls are six decay lengths away.

**Time-lapse.** The same mesh and cut, from the moment the root starts to exude at a constant flux F into soil where the exudate decays (decay length 1.5 R, as in gate check 2b). Every frame is the simulator's own state: four SBDF2 steps per frame, solved with IC(0), frames spaced evenly in log time from 0.02 to 10 R²/D. Cells next to the root reach half their steady level at t ≈ 0.5 R²/D and 90% at 3.5; cells one decay length out (2.5 R from the axis) reach half at 2.0 and 90% at 5.9. The chart follows the mean of the first layer of soil cells, which ends 0.5% below the direct steady solve (dashed line); the slowest part of the field is still settling. The run uses SBDF2 rather than TR-BDF2 because it ends at a steady state (Phase 6, decision 3). For scale only: for a 150 µm root and AHL's diffusivity in free water, 490 µm²/s (Hense et al. 2012), R²/D is about 46 s, so the clip spans about 8 minutes. In soil, tortuosity makes it slower.

&#91;image: Time-lapse on the simulator's 3D root mesh, cut open: exudate from the root spreads into the soil cells and levels off, from t = 0.02 to 10 R²/D, while a chart of the concentration in the first soil layer rises to the dashed steady-state line\]

## Problems the design addresses

Sixteen problems shaped the code. The worst was invisible to the original tests: the grid geometry made diffusion about 10 times too fast while mass was still conserved to round-off.

| Problem | What it would cause | What the code does | Evidence |
| --- | --- | --- | --- |
| Face-to-face distance fixed at 1.0 on the CA-grown grid; true distances are 3-22 pixels | Diffusion about 10 times too fast and patchy, with mass still conserved | A separate `face-distance` accessor, set to the seed-to-seed distance; `edge-weight` stays 1.0 for the isotropy study | Effective diffusivity 10.3 becomes 1.003 (1,600 cells) |
| Pixel staircases overstate diagonal face lengths by up to √2 | The square lattice's directional bias returns through the geometry | Face length √(n\_x² + n\_y²) from the face's boundary steps in x and y | Gaussian error 92% becomes 2.3%, converging at order 1.95 |
| CA growth (alternating 4/8 neighbours) makes slightly octagonal cell boundaries | About 2% excess diffusivity | A nearest-seed Voronoi builder for transport; the CA builder kept unchanged | Effective diffusivity 1.02 becomes 1.00 |
| The explicit step is limited by the smallest cell (8 pixels beside cells of 400) | One run cannot span slow diffusion and a flood event | Backward Euler with preconditioned conjugate gradient, stable at any step | At 100 times the explicit step, error 2.34% becomes 3.42% |
| Mass balance can pass while the physics is wrong | False confidence in results | Every transport feature is checked against an analytic solution | See Gate results |
| Strang splitting biases the steady state by about (decay rate × dt) | 11% steady-state error at k·dt = 0.1 | An unsplit IMEX Euler scheme whose fixed point is the exact discrete steady state | K₀ profile error 1.7% at 6,400 cells |
| Parameters without a source get quietly defaulted | Results that cannot be defended | Each parameter holds value, unit and source; unsourced ones are listed in every report | `flagged-parameters` in each gate script |
| The original notebook kept run state in globals | Re-runs silently reused stale state; parallel runs were unsafe | Explicit world structures, each with its own seeded random state | Replicates run in parallel with no locks |
| Drying a cell changes every concentration in it | Each pool rescaled at every water change, an easy source of error | Pools stored per litre of soil; water content is the storage capacity | Phase 2 results unchanged at uniform water (tested) |
| Published tortuosity relations disagree; Millington-Quirk did worst in Chou et al. (2012) | A conclusion that depends on one relation | Pluggable relative-diffusivity relations: Millington-Quirk, Papendick-Campbell, Mullins-Sommer | Same Phase 3 verdict under all three |
| One signal field cannot say whose signal reached a patch | Graph edges cannot be attributed | Each patch's signal tracked as its own species, exact because transport is linear | Tags sum to the total field |
| Head-form Richards equation does not conserve water | 1-12.5% of the water lost and a lagging front (Celia et al. 1990) | Mixed-form Richards equation | Mass-balance error at most 1.5×10⁻⁸ |
| The Richards Jacobian and the advection matrix are not symmetric | Conjugate gradient cannot solve them | BiCGSTAB with a Jacobi preconditioner and a true-residual check | Converges in every run; solute mass error at most 8×10⁻¹⁴ |
| Central-difference advection oscillates at cell Péclet numbers above 2 | Negative concentrations | Implicit first-order upwind advection | Monotone; its numerical dispersion q·dx/2 is measured in tests |
| Water and solute updated with different fluxes | Solute created or destroyed as water content changes | Transport uses the mean fluxes of the same Richards step | Solute mass error at most 6.1×10⁻¹⁴ in every weather run (one of 36 h, ten of 72 h) |
| The implicit operator was rebuilt at every solver iteration | Solves 6.2 times slower than needed | Operator built once per solve, from a flux stencil precomputed once per world | Commit 125e119 |

## Tools and language

The simulator is Common Lisp on SBCL because the engine already existed, worked and had 1,337 passing checks when the plan began (2026-11-23). All later work extends that engine rather than rewriting it.

| Tool | Role here | Why it was chosen | Cost |
| --- | --- | --- | --- |
| Common Lisp, SBCL 2.6.10 | The whole engine (about 6,000 lines) and its tests (about 4,000) | The existing engine was already a locally conservative finite-volume scheme. SBCL compiles to native code, and the double-float type declarations keep the inner loops fast | Few scientific libraries, so the sparse solvers were written here; fewer readers know Lisp |
| ASDF and Quicklisp | Build definition and dependencies | The standard Lisp build and package tools; one system file fixes the load order | The repo must be linked into Quicklisp's local-projects |
| FiveAM | All 4,863 checks, in 36 test files | The common Lisp test framework; checks are counted, so the count records progress | One fresh SBCL per run, about 85 s |
| lparallel (on bordeaux-threads) | Parallel replicates and chunked per-cell reaction updates | Worlds share no state, so a parallel map needs no locks | None found |
| alexandria | General utilities | The standard utility library, instead of re-writing helpers | None |
| cl-heap | Priority queue for Dijkstra arrival times on GIS polygons | A tested heap rather than a hand-written one | None |
| cl-json, csv-parser, zpng | GeoJSON input and report data, CSV input/output, PNG field images | Small single-purpose libraries | None |
| Git | One commit per plan step or less | The history is the record of what changed and why | Commit messages cannot be fixed without rewriting history, so three small errors stay |

Two alternatives were rejected. Poros, built on the Femlisp finite-element library, was shelved: it lacked local mass conservation and needed six to twelve months of infrastructure before any science. A general sparse-solver library was not used because Lisp has no mature one. The grids are small (at most 10,000 cells), so plain conjugate gradient and BiCGSTAB, in one file of about 400 lines, suffice, and tests check them against known solutions.

## Code rules and why

The rules make every run reproducible and every claim checkable. Several came straight from bugs in the original RhizoCA notebook.

- **Pure functions by default.** Geometry, rate laws, metrics and analysis take values and return values. Each can be tested alone, and the same input always gives the same answer.
- **Mutation is named and confined.** Only functions ending in `!` change state, and only the world they are given. This is kept for per-tick updates, where copying the state would be too slow.
- **No global simulation state.** The notebook kept its state in global variables, so re-runs silently reused stale state and parallel replicates collided. Each run now owns an explicit world structure.
- **Seeded randomness only.** Every grid and layout comes from a recorded seed. The nearest-seed and CA-grown builders draw the same seed points for the same seed, so the two grids can be compared cell for cell.
- **Physics only through the tessellation protocol.** Transport asks a grid only for `neighbors-of`, `cell-area`, `edge-length`, `face-distance` and `boundary-faces`. CA-grown, nearest-seed, GIS-polygon and rectangular grids all run the same physics, and Phase 6's 3D meshes can plug in the same way.
- **Every parameter carries its source.** A parameter without one still runs but is printed as flagged in every report. Example: the receiver threshold is assumed equal to the producer's autoinduction threshold, and says so.
- **Test first.** Each function gets a FiveAM test, written and seen failing before the code. Two Phase 5 tests broke this rule; both are recorded.
- **Mass balance is pass/fail.** It is reported for every transport run, and a run that fails it is not used.
- **Say what is measured and what is assumed.** Each source file header lists its assumptions, for example the rigid soil and the single retention curve of the Richards solver.
- **Leave the isotropy study alone.** `edge-weight` and the CA-grown builder are unchanged, so the published isotropy result stays reproducible.

## Phase 1: geometry and diffusion

Phase 1 made diffusion match the analytic solution. On nearest-seed grids the error against a spreading Gaussian fell from 92% to 2.3% at 1,600 cells, converging at second order.

| Choice | Why | Alternative not taken |
| --- | --- | --- |
| Cell-centred two-point flux finite volumes: flux = D · L / d · (C\_j − C\_i) across each face | The flux from i to j is exactly minus the flux from j to i, so mass is conserved cell by cell. On Voronoi cells the segment between two seeds is perpendicular to their shared face, which makes the two-point flux consistent | Finite elements (Femlisp) conserve mass only globally unless Raviart-Thomas elements are built; multipoint fluxes are needed only on non-orthogonal grids |
| A separate `face-distance` in the protocol, beside `edge-weight` | Front propagation needs a hop weight of 1; diffusion needs the real distance. One number cannot serve both | Changing `edge-weight` would break the published isotropy study |
| Keep each cell's seed and hold the cell's value there | The seed is the point where a two-point scheme's value lives, so sources and analytic comparisons use it | Centroids: tested in Phase 2 and gave a larger error |
| Nearest-seed grid: each pixel goes to its closest seed, found through square bins of about one seed each | A pixelated true Voronoi diagram, built in time proportional to the pixel count | An exact polygon Voronoi library: not needed, since the pixel grid reaches 2.3%, and voxels extend the method to 3D |
| Face length √(n\_x² + n\_y²); neighbours only through 4-connected pixels | A straight face drawn in pixels is a staircase of exactly n\_x and n\_y steps. Corner-only contacts carry no real face and drop out | Counting boundary pixels overstates diagonal faces by up to √2 |
| A flux stencil precomputed once per world, in compressed sparse row form | Geometry does not change during a run, so it is read once. Conductances are kept undivided by area, so the matrix is symmetric | Walking the protocol every tick, as the first version did |
| Backward Euler, (A + dt K) c′ = A c, solved by conjugate gradient with a Jacobi preconditioner | Stable at any step. The matrix is symmetric positive definite, which conjugate gradient needs, and an M-matrix, so no negative concentrations appear. Tolerance 10⁻¹⁵, and an error if the solver fails, because mass is conserved only as well as the system is solved | Crank-Nicolson is second order in time but can oscillate at large steps; a direct solver needs a sparse factorisation library Lisp lacks |
| Diffusivity per cell and per species, harmonic mean on faces | The harmonic mean is the exact conductance of two half-cells in series, so a jump in diffusivity gives the right flux. Phase 3 needs diffusivity to follow water content | The arithmetic mean overstates flux across a dry-wet boundary |

The explicit step was kept for checking. Where both are stable they agree: 2.34% and 2.35% error at the same step. The implicit step at 100 times that step still gives 3.42%.

## Phase 2: signalling chemistry

Phase 2 replaced the PFAS demonstration chemistry with AHL quorum sensing. Its three gate checks matched theory within 1.7% (steady profile), 0.04% (quorum switch) and 0.3% (calling distance).

The model has producer and receiver patches: immobile biomass, fixed during a run. Producers make AHL at a basal rate plus an induced rate, switched on by AHL itself through a Hill function, as fitted for *Pseudomonas putida* IsoF by Fekete et al. (2010). AHL is lost by abiotic hydrolysis (half-life 125 h) and by Michaelis-Menten biodegradation, and it sorbs onto soil at a finite rate. The root releases exudate from its surface as a boundary source.

| Choice | Why | Cost or alternative |
| --- | --- | --- |
| AHL first | The best-parameterised signal class: production, threshold, hydrolysis, biodegradation and sorption all have published values | Strigolactones lack a sorption coefficient and an exudation flux, so the root exudate stays a placeholder |
| Reactions written as data: species, stoichiometry, rate law | The same engine runs the AHL set and the PFAS set, which moved to `examples/` to show the engine stays general | None |
| Sorption as a finite-rate reaction | Sheng et al. (2018) measured sorption kinetics (rate 0.33 /h), not only an equilibrium | The analytic ranges assume instant equilibrium, so they are a lower bound on the simulated day-one range (+12%) |
| Exudation per unit length of the root's pixel-face perimeter | Keeps the source local and exact; a helper converts a total root rate | A Voronoi root face is longer than the straight root, so either choice needs a stated convention |
| IMEX Euler as the default scheme: (A + dt K) c′ = A (c + dt f(c)), diffusion implicit and reactions explicit, unsplit | Strang splitting biases the steady state by about (decay rate × dt): 11% at k·dt = 0.1. IMEX's fixed point is exactly the discrete steady state, and steady range is a thesis quantity | Explicit reactions need dt × rate below 1 to stay positive; Strang splitting with RK4 reactions stays available |
| Steady profile checked against the K₀ Bessel solution | The 2D grid is a slab uniform in depth, so a patch is a line source and the steady profile is K₀(r/λ), not 1/r | None |
| Quorum switch checked in a well-mixed population | There the predicted switch density is exact: the fold at 25.8 nM gives 3.53×10⁸ producers per litre | A finite colony in open soil would need its own prediction |
| Calling distance at steady state and after one day | With hydrolysis only, steady state is about three years away, so the day-one range is the one to compare with observed distances of 4-78 µm (Gantner et al. 2006) | Both are reported |

The sensitivity table shows what the calling distance depends on. At steady state its elasticity is +0.40 to source strength, −0.50 to decay rate and 0 to sorption. After one day, sorption matters as much as elapsed time (elasticity −0.50) in abiotic soil, but little (−0.03) with 10⁹ degraders per litre.

One finding is open but explained. The K₀ error falls at order 1.2-1.4, not 2. The first-order part is angular: a one-cell source is a point source plus a small dipole. The azimuthal-mean error converges at order 2.08.

## Phase 3: soil water

Phase 3 tested the central claim with water content prescribed cell by cell. Moisture, not sorption, gates signalling range in all 12 cases: the sensitivity ratio was at most 0.48, against a decision threshold of 2.

Water enters the range three ways. It sets the effective diffusivity D\_s = D₀ ξ(θ). It sets how much dissolved signal is exposed to hydrolysis. And it sets the storage capacity θ + ρ\_b K\_d, which slows a front by the retardation factor 1 + ρ\_b K\_d / θ.

| Choice | Why | Cost or alternative |
| --- | --- | --- |
| Water prescribed, no flow solver | The plan's minimum thesis result: it isolates the effect of moisture before flow adds its own | Water content and flux are not linked until Phase 5 |
| Every pool stored per litre of soil, with water content as the storage capacity of dissolved signal | Drying then rescales nothing: biomass counts stay put and the mass ledger is unchanged. Diffusion acts on the pore-water concentration m / θ | Phase 2 numbers are restated in soil units; a test shows they are equal at uniform water |
| Rate laws read the pore-water concentration | Bacteria respond to concentration in water, not per litre of soil | None |
| Relative diffusivity as a plug-in: Millington-Quirk θ^(10/3)/φ², Papendick-Campbell 2.8 θ³, Mullins-Sommer δθ² + μθ | The relations disagree. Chou et al. (2012) found Millington-Quirk worst and the Mullins-Sommer quadratic best for a sand and a sandy clay loam | Three relations triple the runs; the quadratic is zero below a threshold (0.12 in sand, 0.25 in sandy clay loam) |
| Wet/dry cycles imposed as a schedule of water contents | Tests whether the range follows moisture up and down, with solute conserved through drying | No flow, so no direction |
| Transition water content θ\* = where the range has fallen to half its value at θ = 0.45; elasticities by ±1% | The plan named a decision point "near the transition" without defining it | Another definition would move θ\*, but the largest ratio was 0.48, far below 2 |

The 12 cases are three diffusivity relations, two degradation scenarios (none, and 10⁹ degraders per litre) and two measures (steady and day-one range). Sorption never moves the steady range, so it can only matter for the range reached within one wet spell.

One finding came from comparing simulation with theory. The simulated day-one range was 738 µm against 656 µm from the equilibrium-sorption formula (+12.4%), and the gap did not shrink with smaller steps. It is physical: sorption takes about 100 s to equilibrate, which lets the front run ahead. The analytic tables are therefore a lower bound on the range reached in finite time.

The trends agree with Ziadne et al. (2026), who measured signalling distances of the strigolactone analogue GR24 of 0.05-14.2 mm in three soils: wetter soil lengthens the range, biodegradation shortens it, and stronger sorption shortens it in finite time.

## Phase 4: signalling networks

Phase 4 found a critical water content. With 10⁹ degraders per litre, a network of 600 patches percolates at θ\_c = 0.244 ± 0.013 (Millington-Quirk), against a prediction of 0.249 made before any simulation.

| Choice | Why | Cost or alternative |
| --- | --- | --- |
| A directed graph: an edge from i to j when i's signal reaches j above j's threshold | Patches differ in strength and threshold, so a link can work one way only | Twice the bookkeeping of an undirected graph |
| An edge decided by a "reach" function of the two patches and their distance | The same graph code serves the analytic calling distance and fields measured in a simulation | None |
| Both weak components (signal passes at least one way along each link) and strong components (every member can relay to every other) | A network can be connected only one way. Phase 5 shows this is what flow does | None |
| Spanning = a weak component reaching from the left strip to the right; strip width = the connection radius; no wrap-around | Standard choices for finite percolation samples | The finite-size θ\_c differs from the infinite-domain value by about 0.005 |
| Uniform water and equal patches give a random geometric graph | Its threshold is known: mean degree 4.512 (Mertens & Moore 2012). This gives an independent prediction of θ\_c from the calling distance alone | Real patches differ; heterogeneity is not covered yet |
| 20 seeded layouts per water content | θ\_c comes with a spread across layouts, as the gate asks | Parameter ensembles beyond the three relations and two K\_d values are not run |
| Each patch's signal as its own species ("tags") for edges in time-varying runs | Transport is linear, so each tag is exactly that patch's contribution. Shared Michaelis-Menten saturation stays exact: each tag is degraded in proportion to its share | One extra species per patch, so runs scale with the number of patches |
| Damköhler number k·L²/D\_s reported per link | Says whether decay or transport limits each link; the Péclet number is zero until Phase 5 adds flow | None |

The three relations give θ\_c = 0.244 (Millington-Quirk), 0.232 (Papendick-Campbell) and 0.304 (Mullins-Sommer), each within 0.006 of its prediction. Sorption strength made no difference at steady state, as Phase 2 predicted. In abiotic soil on day one, by contrast, θ\_c moves from 0.107 to 0.152 when K\_d rises from 33.6 to 84.3 L/kg. The median Damköhler number at θ\_c is 5.4, so decay limits most links.

Hysteresis was present in link density, a gap of 1.13 in mean degree between wetting and drying. But the run did not cross the percolation transition: its 12 patches sat too close, and quorum feedback was saturated. Phase 5 repeats it with a sparser layout.

## Phase 5: water flow

Phase 5 added water flow (Richards' equation) on the same cells as diffusion, and moves signal with the same water fluxes. It reproduces the Celia et al. (1990) infiltration benchmark with a mass-balance error of 1.5×10⁻⁸, against the gate's 10⁻³.

### Water flow

| Choice | Why | Cost or alternative |
| --- | --- | --- |
| Van Genuchten retention with Mualem conductivity | The form of the Celia benchmark, with published parameter sets per soil class (Carsel & Parrish 1988). The derivatives are written by hand and checked against finite differences | No wetting/drying hysteresis in the soil itself; for n < 2 the conductivity derivative grows without bound near saturation |
| Mixed form: storage written as θ(h) − θⁿ, not C(h) · (h − hⁿ) | Water is conserved as exactly as the equations are solved; this is Celia et al.'s argument. The head form is kept only to repeat their comparison | Needs θ(h) and its derivative at every iteration |
| The same two-point flux stencil as diffusion | Richards' equation is routinely solved with this cell-centred scheme, and one geometry serves water and signal | None found |
| Face conductivity: arithmetic mean of the two cells (Celia's choice); upstream as an option | Second order on a smooth profile (error 6.0×10⁻⁵ to 3.9×10⁻⁶ over two refinements), against first order for upstream | Upstream is more robust for sharp fronts into very dry soil |
| Newton's method on the full Jacobian | Converges quadratically near the solution; Celia et al.'s modified Picard iteration converges linearly | The Jacobian is not symmetric and needs hand-derived dK/dh |
| BiCGSTAB with a Jacobi preconditioner, and a restart when the true residual drifts from the recursive one | Handles non-symmetric systems with short recurrences and fixed memory; GMRES stores one vector per iteration | It can break down, which raises a solver-failure condition, and the step is retried smaller |
| Newton stops when every cell's residual, R\_i · dt / A\_i in absolute value, is at most 10⁻¹⁰ | That quantity is the water-content error per cell, which is exactly what mass balance measures | None |
| Adaptive step: ×1.25 after an easy step (3 iterations or fewer), ×0.5 after a failure or a hard step (8 or more); lands exactly on output times | Infiltration fronts need small steps, drainage allows large ones. The benchmark day took 386 steps and 0.97 s | None |
| Boundary faces added to the tessellation protocol; boundaries of fixed head, fixed flux, free drainage and "atmospheric" | Each grid reports its own outer faces, so boundary physics stays grid-independent. The atmospheric boundary takes the requested rain or evaporation unless the soil cannot deliver it; excess rain runs off | Ponded water is not stored |
| A rectangular grid builder | Celia's column is a one-cell-wide rectangular grid, and the same protocol runs it | None |

### Signal carried by water

| Choice | Why | Cost or alternative |
| --- | --- | --- |
| Implicit first-order upwind advection, solved with diffusion in one BiCGSTAB system | Stable at any step and monotone, so no negative concentrations; it moves solute with exactly the fluxes the water step used | Numerical dispersion of about q·dx/2: about 8% of D\_s at 20 µm cells and q = 1 µm/s, which shortens upstream ranges most |
| Each world step: Richards over the step, then the new water content, then the step's mean fluxes, then transport | Per cell, the water balance and the solute balance are the same equation, so no solute appears or vanishes as water content changes. Signal leaving the domain is counted as exported | A first-order sequential coupling |
| A species moves with water if its free-water diffusivity is above zero | The Phase 3 convention for "dissolved" | A dissolved species that does not diffuse would stay put; there is none |
| Directional analytic solutions: exp(q·x / 2D) times the still-water solution with decay k + q²/4D | The factor holds for both the steady and the transient point source, so the Phase 2 functions are reused | None |
| Flow-driven water content for the percolation repeat: steady rain on deep free-draining soil, where K(θ) = q | The simplest flow-driven state, linking water content and flux one to one | Roots and soil layers would make both vary in space; not covered |
| In flow runs, the signalling soil follows the hydraulic soil: porosity = θ\_s, bulk density 2.65(1 − θ\_s) | Replaces two flagged defaults with values consistent with the sandy clay loam | Ranges at a given θ differ from the Phase 3-4 tables; flow and still water share the soil, so their comparison holds |
| The weather run's 1.2 mm window is driven by the top of a 30 cm soil column | The first design fixed the window's bottom head, which pinned its water content near 0.26, so drying was never tested | One column, one weather sequence |

### What flow changes

- **Onset is set by water content alone.** Under steady rain the network forms between 10⁻⁴ and 10⁻³ µm/s (θ 0.18-0.22), exactly as in still water at the same θ; Péclet numbers there are at most 0.01.
- **Storms make the network one-way.** At 0.3 to 3 µm/s it stays weakly connected, but the share of one-way links rises from 20% to 84%, and the largest strongly connected group falls from 98% of patches to 2%.
- **History matters.** In a 36 h weather run, at θ = 0.235 patches had 1.75 links each after rain, against 0.75 at the same θ before it. In that run (layout 3) advection halved the second-cycle hysteresis gap (0.21 against 0.44 in mean degree) and doubled the share of one-way links during rain (42% against 20%). Over five layouts the one-way effect holds in every layout on both days measured; the gap narrows by only 0.06–0.08, and in every layout only on day 3 (Three-day weather run, below).
- **The analytic ranges hold under flow.** On 6,400 cells the simulated ranges are 5.8%, 5.0% and 8.2% above theory downstream, across and upstream. Most of the common 5% is the formula's linearised biodegradation: with linear degradation the crosswind gap is 0.1%.

## Three-day weather run

The network rebuilds with every rain and shrinks, but never breaks, in every dry spell. From the second day on, each 2 h rain more than doubles the links between patches; by the end of each 22 h dry spell they fall back to 1.2–1.4 per patch. Hysteresis persists on every day measured, and advection's one large, consistent effect is to nearly double the share of one-way links during rain.

Ten 72 h runs: five patch layouts (seeds 1–5), each with and without advection, under the 36 h run's weather, window and column (2 mm/h rain for the first 2 h of each day, then 4 mm/day evaporation; 1.2 mm, 1,600 cells, 12 patches, 30 cm column). Water content is identical in all ten runs: it climbs from 0.15 to 0.35 within 2 h of rain and is back below 0.16 19 h after the rain began. Day 1 is a spin-up, since the signal starts at zero and the soil at h = −80 cm, so the comparisons use days 2 and 3.

Every run conserved solute mass to 6.1×10⁻¹⁴ or better. A separate run of layout 3, made to record the time-lapse, reproduced the ensemble's layout-3 results exactly: all 144 samples, with and without advection. A run is fixed by its seeds.

&#91;embedded content: weather-3day ensemble, scripts/phase5-gate.lisp section 2d at commit 59ee538 · 10 runs of 72 h, means over 5 layouts\]

On days 2 and 3, links roughly double within 30 minutes of the rain reaching the window, then fall through the whole dry spell. With advection the one-way share spikes only while rain drives water down; in the dry spells the two runs match.

Means ± SD over the five layouts. The last column pairs each layout with itself, so its own geometry cancels.

| Measure | With advection | Without advection | With − without, paired |
| --- | --- | --- | --- |
| Links per patch at the rain peak, day 2 | 2.38 ± 0.55 | 2.53 ± 0.67 | −0.15 ± 0.14, lower in 4 of 5 |
| Links per patch at the rain peak, day 3 | 2.65 ± 0.60 | 2.87 ± 0.79 | −0.22 ± 0.28, lower in 4 of 5 |
| Links per patch at the end of the dry spell, day 2 | 1.17 ± 0.24 | 1.23 ± 0.25 | −0.07 ± 0.22, lower in 3 of 5 |
| Links per patch at the end of the dry spell, day 3 | 1.25 ± 0.31 | 1.40 ± 0.36 | −0.15 ± 0.18, lower in 4 of 5 |
| One-way share of links during rain, day 2 | 46% ± 6% | 26% ± 8% | +20 ± 5 points, higher in 5 of 5 |
| One-way share of links during rain, day 3 | 44% ± 7% | 22% ± 6% | +22 ± 6 points, higher in 5 of 5 |
| Hysteresis gap in links per patch, day 2 | 0.28 ± 0.09 | 0.34 ± 0.22 | −0.06 ± 0.15, lower in 3 of 5 |
| Hysteresis gap in links per patch, day 3 | 0.25 ± 0.15 | 0.32 ± 0.17 | −0.08 ± 0.04, lower in 5 of 5 |

Links per patch = directed links ÷ 12. The one-way share is taken at the rain sample where it is highest. The hysteresis gap is the mean difference in links per patch between the drying and the wetting branch at equal water content, over 20 levels across that day.

- **Dry spells cut the network back; they do not break it.** No run fell below 0.83 links per patch on days 2–3, and the largest connected group never dropped below 3 of the 12 patches. The survivors are the short links: in layout 3 they average 190–250 µm, against 340–380 µm at the rain peak.
- **History matters every day.** At equal water content the drying soil holds more links than the wetting one in 19 of 20 run-days. In the 20th (layout 2 with advection, day 3) the two branches cross.
- **Advection changes direction more than number.** During rain it raises the one-way share by 20–22 points in every layout. It lowers peak links slightly and narrows the day-3 gap in all five layouts, but on day 2 the gap's sign depends on the layout: the 36 h run's halved gap was layout 3 alone. In the dry spells one-way shares are about equal (19% against 17%), since the imposed evaporation flux is a twelfth of the rain flux.
- **The daily cycle has not settled.** Water content repeats from day 2 on, but the rain peak rose from day 2 to day 3 in all ten runs, by 0.27 links per patch with advection and 0.33 without. In layout 3 the pore-water AHL at the end of each dry spell, compared at the same water content, rose 11–13% from day 1 to day 2 and 3–4% more by day 3: the signal is still building up, more slowly each day.

**Time-lapse.** The animation below plays layout 3 through all 72 h in hourly frames, with advection on the left and without on the right. Colour is the total pore-water AHL; grey lines are two-way links and orange arrows one-way links, pointing to the listener. An [interactive version](https://claude.ai/artifact/VXgNqqMf828V4BiKvaYKsV) adds a scrubber, a water-content layer and each patch's calling zone on hover.

&#91;image: Time-lapse of layout 3 over 72 h in hourly frames: total pore-water AHL and links between 12 patches, with advection (left) and without (right), above a strip of the window's mean water content with the rains shaded\]

## Week-long weather run

The daily cycle settles within a week. By day 7 links per patch change by less than 0.01 from one day to the next, and advection holds the network 0.16 links per patch below the run without it.

Ten 168 h runs repeat the three-day ensemble: five layouts, each with and without advection, same weather, window and column. They use code that takes time-varying boundaries at the middle of each 30 s step (commit 9680782). The old end-of-step rule skipped the last rain step of every day, and at 72 h and 144 h it gave the window one rain step the column did not get. Now every day starts alike: at each midnight the window's inflow is −0.23 µm²/s and its water content 0.007 above the column's. Mass error is at most 2.3×10⁻¹³.

&#91;embedded content: weather-7day-midpoint ensemble, scripts/phase5-gate.lisp section 2d at commit 9680782 · 10 runs of 168 h, means over 5 layouts\]

- **The cycle settles.** The largest day-to-day change in daily mean links, over the five layouts, roughly halves each day after day 4. The rain peak stops growing after day 4: 2.62 links per patch with advection, 2.90 without.
- **Advection's cut grows, then holds.** With advection the network sits 0.11 links per patch below the run without it on day 3 and 0.16 below from day 5 on, lower in all five layouts on every day from day 3. In the dry spells the one-way share stays higher with advection, 19% against 16%.
- **Hysteresis persists but is still shrinking.** The gap in links per patch falls from 0.215 on day 3 to 0.175 on day 7 with advection, and from 0.276 to 0.198 without. It has not levelled off by day 7.
- **The three-day numbers barely move.** The skipped rain step left days 2–3 of the three-day run 0.01–0.03 links per patch low; none of its conclusions change.

**Time-lapse.** Layout 3 through the week in 2-hour frames, with advection (left) and without (right). From day 4 each day's rebuild and cut-back of the network looks nearly the same.

&#91;image: Time-lapse of layout 3 over 168 h in 2-hour frames: total pore-water AHL and links between 12 patches, with advection (left) and without (right), above a strip of the window's mean water content with the rains shaded\]

## Flux-limited advection

A van Leer flux limiter removes most of the direction-dependent error that upwind advection leaves in the point-source check. At 6,400 cells the spread between the upstream and downstream ranges falls from 2.4 to 0.9 points.

Face values follow Darwish & Moukalled (2003) for unstructured cells, with a choice of four limiters (minmod, van Leer, MC, superbee). They are solved implicitly by deferred correction against the unchanged upwind matrix, at 11–14 extra solves per step. Upwind stays the default. In a 1D pulse test the variance grows by 125 with no numerical dispersion and by 175 with upwind: minmod gives 128.3, van Leer 125.4, MC 125.0 and superbee 121.8, which sharpens smooth profiles. All four keep the solution non-negative and its total variation from growing.

| Cells | Face values | Downstream | Across | Upstream | Upstream − downstream | Run time |
| --- | --- | --- | --- | --- | --- | --- |
| 1,600 | upwind | +7.3% | +5.7% | +14.4% | +7.1 points | 287 s |
| 1,600 | van Leer | +8.0% | +4.1% | +12.0% | +4.0 points | 1,760 s |
| 6,400 | upwind | +5.8% | +5.0% | +8.2% | +2.4 points | 3,597 s (on the laptop) |
| 6,400 | van Leer | +6.5% | +5.0% | +5.6% | −0.9 points | 9,031 s |

Calling distance from one induced producer under steady rain (gate 2b: q = 1 µm/s, 10⁹ degraders per litre), simulated minus analytic. The common offset of about 5% is the analytic solution's linearised Michaelis–Menten degradation, not advection. Mass error is at most 1.9×10⁻¹³. At 1,600 cells the limiter removes less of the asymmetry than refining to 6,400 cells does; at 6,400 it brings the three directions within 1.5 points of each other.

## Root water uptake

A root taking water raises the signal next to it by 5–7% by evening, a quarter of what the drying of the whole profile does (24–27%). Links between patches barely change.

Roots take water as a sink in Richards' equation, scaled by the Feddes stress response with HYDRUS-1D's potato parameters (Slama et al. 2019). They take no AHL, so it stays behind and concentrates. In the 30 cm column the roots follow Jackson et al.'s (1996) crop profile (β = 0.961) and transpire 2 mm/day as a half-sine from 06:00 to 18:00. In the window one root of 130 µm radius sits at the centre. It takes its share of the column's uptake at 0.6 mm depth: 13.2 µm²/s on average, 41 µm²/s at midday.

Two checks come first. The uptake reproduces the steady radial solution of the matric flux potential (Gardner 1960; de Jong van Lier et al. 2008) within 0.06% on square cells and 0.34% on 1,600 Voronoi cells. A root drawing water from a closed box leaves all the solute behind: concentration rises 16% next to it and 14% in the far corner, and the water balance closes to 8×10⁻⁹.

The runs pair three configurations in each of five layouts, 72 h, with advection: **A**, no transpiration, root inert; **B**, the column transpires, the window's root inert; **C**, as B, and the window's root takes water. B − A is the drying of the profile, C − B the root's own effect. A closed 1.2 mm window holds only a third of a day's uptake, so its sides and bottom take the column's pressure head at each depth. Uptake stayed at 99–100% of demand; mass error is at most 6.1×10⁻¹⁴.

| Measure | Profile drying (B − A), day 2 | Day 3 | Root uptake (C − B), day 2 | Day 3 |
| --- | --- | --- | --- | --- |
| AHL next to the root at 18:00 | +24% (5/0) | +27% (5/0) | +5.3% (5/0) | +6.5% (5/0) |
| Mean AHL in the window at the end of the day | +8.7% (5/0) | +10.9% (5/0) | +0.5% (5/0) | +0.7% (5/0) |
| Links per patch, daily mean | −0.051 (0/5) | −0.035 (0/5) | +0.015 (5/0) | +0.016 (5/0) |
| One-way share in the dry spells | −0.8 points (1/4) | −1.1 points (1/4) | −1.1 points (1/4) | −0.7 points (1/4) |
| Hysteresis gap in links per patch | +0.029 (4/1) | +0.044 (5/0) | +0.012 (5/0) | −0.005 (3/2) |

Change in the five-layout mean; in brackets, the layouts where the measure rose / fell. AHL next to the root is the mean over the 34 soil cells that touch it.

**Time-lapse.** Layout 3 over 72 h in hourly frames: the root taking water (C, left), the root inert (B, middle), and the change in AHL from B to C (right). By 18:00 on each day AHL has piled up within about 150–200 µm of the root, by up to 26% in single cells; farther out the change stays within the frames' 2% precision. The two runs have the same links in 90 of the 144 half-hourly samples and differ by one or two links in the rest.

&#91;image: Time-lapse of layout 3 over 72 h in hourly frames: total pore-water AHL and links between 12 patches with the root taking water (left) and inert (middle), the change in AHL between them (right), and a strip of the window's mean water content with rain and transpiration hours shaded\]

- **The root's drawdown is understated.** At noon the soil next to the root is only 0.0007–0.0009 drier than the window as a whole, in every layout. Holding the window's edges at the column's heads, 0.6 mm from the root, pins the soil there; at 1 cm of root per cm³, half the spacing between roots is 5.6 mm, so the real drawdown is about 2.5 times larger. The root's effect on the signal may be understated too; that is untested.
- **The hysteresis measure needed fixing.** The gate first showed the root halving the day-2 gap (−0.20 in all five layouts). The measure counted every rise in water content as wetting, and with a root the window refills slightly between 17:00 and 18:00, by at most 0.00035, as uptake falls below the inflow from the sides. Wetting now means a rise while rain falls (commit 42d6efb). Runs without a root have no such rises, so none of their gaps change.
- **Assumed.** Transpiration of 2 mm/day is a scenario: with 4 mm/day evaporation it matches FAO-56 mid-season potato demand, but it splits evaporation and transpiration 2:1, as for a partial canopy. The root length density (1 cm/cm³) comes from one study (Vos & Groenwold 1986), and the root radius from a Wageningen report rather than a journal paper.

## Phase 6: 3D transport core

Phase 6 moved the engine to three dimensions before the parameter work. Around a single cell or a small colony a signal falls off as 1/r in 3D, but as ln r around a 2D slab "patch", which is a column of cells through the whole depth. The slab therefore overstates calling distances, whatever the parameter values. All of this work is on branch phase6-3d.

- **One protocol, now in 3D.** The tessellation protocol gained a cell point and a spatial dimension. In 3D a cell's "area" is its volume and an "edge length" is a face area, so the flux code did not change, and every 2D result stayed bit-identical.
- **Exact, graded 3D Voronoi meshes.** The engine builds each cell by clipping its seed's box with the bisector planes of nearby seeds, on four threads. Cells are fine at bacteria and at the root surface and coarse far away, because micrometre features sit in millimetre domains.
- **A conforming root.** Mirrored pairs of seeds on either side of the root surface make that surface a layer of cell faces (the mesh picture above). On the 150 µm scenario root, the meshed surface is within 0.14% of the true area.
- **An incomplete-factorisation preconditioner**, IC(0) for CG and ILU(0) for BiCGSTAB. It cuts iterations about threefold but doubles their cost, so it saves time only in steady solves, on graded meshes and at long steps. It is the default for steady states; time steps keep Jacobi.
- **A cost table** for the mesh sizes of Phases 7 and 8 (below).

### What the gate found

The Gaussian, Celia, mass and implicit-against-explicit items passed at the first run (their rows are in Gate results). Two items did not:

- **The point source read low on graded meshes**: 1.6–2.9% low at grading g = 0.1 (the rate at which cell size grows with distance), with single cells up to 9% off. The cause was where values were read, not how they were computed. The two-point flux treats each value as sitting at its cell's seed, but the mass balance holds for the whole cell. On a graded mesh a cell reaches farther toward its coarse side, so its centroid lies about 0.55 h|∇h| beyond its seed, and the value belongs there. Read at the seed, the field looks low.
- **The largest Phase 7 mesh does not fit.** 2 µm cells at g = 0.05 around a 150 µm root make 1.04 million cells, needing about 7.6 GB; the desktop leaves 6.3–6.9 GB free. At g = 0.1 the same window has 565,000 cells and runs.

### Three changes after the gate

All three were decided on 2026-12-09 and implemented the same day (commits e9d751f to 08833ba). How each works and why it was chosen, with the measurements and sources, is in the [methods doc](https://claude.ai/artifact/ETd2Ls25M3YC74UB1pxE6d): "The grading bias" covers the first two, "Time integration and steady states" the third.

1. **Relaxed meshes, read at their centroids.** Ten density-weighted Lloyd iterations move each seed to its cell's centroid, weighted by h⁻⁵ so that the grading survives (Gersho 1979; Du, Faber & Gunzburger 1999). Values are then read at the cell centroids, while fluxes still use the seeds. Reading at the centroid helps only on a relaxed mesh. On a raw one each cell's own offset is random, and reading at the centroid more than doubles the error. So the reading point is a property of each mesh, set by its builder.
2. **The point-source gate, restated.** Band means must be within 1%, and every cell within 2% beyond four source-cell spacings (4 h₀). Cells nearer the singular source pass if their error falls as the mesh is refined. Next to a point source the field changes by about 40% across one cell, so a fixed 2% bound there tests resolution, not correctness.
3. **Second-order time steps, with a positivity check.** Backward Euler needed about 128 steps for a 0.25% time error, where BDF2 needed about 10. Two schemes were added. `:tr-bdf2` (Bank et al. 1985) is one-step, so it fits inside the existing splitting. `:sbdf2` (Ascher, Ruuth & Wetton 1995) is two-step and keeps the exact steady state. Halving the step divides their error by 4, against 2 for backward Euler. No second-order linear method stays positive at every step size (Bolley & Crouzeix 1978), so both check every step and stop, naming the species and cell, if a concentration falls below zero. TR-BDF2 sits inside the splitting, so it also carries the splitting's error at steady state, which grows with the step. Around a root source this was 4.6% at a step of 0.05 R²/D and 0.23% at 0.005 (2026-12-09). SBDF2 has no such error, so runs that approach a steady state should use it.

**Animation.** Change 1 on the root mesh of the mesh figure above. Step 0 is the raw mesh: seeds drawn at random to the target density, so neighbouring cells differ in size by 17% on average, and a seed sits 0.22 h from its cell's centroid. Each Lloyd step moves every seed to its cell's centroid, weighted by h⁻⁵, and rebuilds the mesh; the root surface's mirrored seed pairs are added after each step. Most of the change comes in the first three steps. By step 10 the size step is 11% and the offset 0.10 h. That is close to the 0.08 h offset towards the coarse side that the grading itself causes (about 0.55 h |∇h|), and that remaining offset is why relaxed meshes are read at their centroids.

&#91;image: Animation of ten density-weighted Lloyd steps on the simulator's 3D root mesh, cut open: irregular cells of mixed sizes become rounder and grow smoothly away from the root, while charts of the mean seed-to-centroid offset (0.22 h to 0.10 h) and the mean size step between neighbours (17% to 11%) fall\]

### The point source after the changes

Relaxed meshes, read at their centroids. λ is the decay length and h₀ the spacing at the source; mass balance is within 2.4 × 10⁻¹³ on every mesh.

| Mesh | Cells | Largest band mean | Largest cell beyond 4 h₀ | Read at the seeds instead | Verdict |
| --- | --- | --- | --- | --- | --- |
| g = 0.05 | 85,658 | +0.09% | 1.53% | −0.40 to −0.51% | Pass |
| g = 0.1, two seed sets | 20,546 and 20,555 | +0.75% | 3.22% and 3.38% (at most 1.78% out to 2 λ) | −1.16 to −1.48% | Band means pass; per cell fails |
| g = 0.1, far cells capped at 0.25 λ (a check, compared out to 3 λ) | 114,717 | +0.43% | 1.92% | not printed | Would pass |

At g = 0.1 every cell is within 2% out to two decay lengths. Beyond that the cells grow to 0.25–0.55 λ, and with them capped at 0.25 λ every cell passes. So the remaining failure is resolution in the far field, not misreading. Near the source, the 95th-percentile error falls from 12.8 to 2.5 to 0.75% as the source spacing halves twice, as the restated gate requires. The root check (2b) reads +0.4 to +0.6%. That is a first-order error from discretising the root surface: it halves with the surface spacing and does not depend on grading or relaxation.

### Cost

Measured alone on this machine (8 threads, 15.6 GB), for one species and one 60 s backward Euler step with D = 490 µm²/s, using the IC(0) preconditioner:

| Mesh | Cells | Build | Peak memory | One 60 s step | Per simulated hour |
| --- | --- | --- | --- | --- | --- |
| Uniform | 16,000 | 3.0 s | 0.55 GB | 0.4 s | 0.4 min |
| Uniform | 128,000 | 29 s | 1.0 GB | 8.9 s | 8.9 min |
| Uniform | 512,000 | 134 s | 2.7 GB | 86 s | 86 min |
| Phase 8 percolation window, 1 mm at 20 µm | about 125,000 | 30 s | 0.93 GB | 5.2 s | 5.2 min |
| Phase 8 root, 10 µm | about 196,000 | 51 s | 1.4 GB | 4.5 s | 4.5 min |
| Phase 7 root window, 4 µm, g = 0.1 | about 150,000 | 40 s | 1.1 GB | 4.2 s | 4.2 min |
| Phase 7 root window, 2 µm, g = 0.1 | about 565,000 | 170 s | 3.4 GB | 24.9 s | 24.9 min |
| Phase 7 root window, 2 µm, g = 0.05 | 1.04 million | not built: needs about 7.6 GB |  |  |  |

The 2 µm window at g = 0.1 takes 25 s per 60 s step, about 10 hours of computing per species per simulated day. The levers are longer steps, now second-order accurate, quasi-steady solves and a faster solver. CG iterations grow with mesh size (153 at 16,000 cells, 480 at 512,000); how far Morton ordering and multigrid would cut that is the next question.

## How correctness is checked

Every transport feature is compared with an analytic solution, because mass balance alone missed a tenfold diffusion error. On top of that come test-first unit checks, mass balance as pass/fail, and one gate per phase.

| Feature | Reference it is checked against |
| --- | --- |
| Diffusion | A spreading Gaussian, width² = s₀² + 2Dt: relative L2 error, and effective diffusivity from the growth of the mean squared radius |
| Sorption | Front delay by the retardation factor R = 1 + ρ\_b K\_d / θ |
| Steady reaction-diffusion | The K₀ Bessel profile around a single producer |
| Quorum induction | The fold of the well-mixed steady states, which gives the switch density |
| Calling distance | Closed forms for its value and its elasticities, steady and transient |
| Percolation | The random-geometric-graph threshold, mean degree 4.512 |
| Soil hydraulics | Finite differences for both derivatives of the van Genuchten-Mualem curves |
| Richards flow | A hydrostatic column (no flow), unit-gradient drainage, steady infiltration against a numerical quadrature of Darcy's law, and the Celia benchmark |
| Advection | The directional point-source solutions, and the numerical dispersion predicted for upwinding |
| Linear solvers | Systems with known solutions; the matrix-free operator against an explicit matrix product |

- **Test first.** Each of the 3,912 checks up to Phase 5 was written and seen failing before its code, except two Phase 5 tests, which are recorded. The suite runs after every change, in a fresh SBCL.
- **Mass balance is pass/fail.** Each signal keeps ledger pools for production, loss and export, so dissolved + sorbed + lost + exported − produced must stay constant. For water, storage change must equal cumulative boundary inflow.
- **Errors must fall at the expected rate.** A scheme can match one resolution by luck, so the gates refine the grid: diffusion converges at order 1.95, the arithmetic-mean Richards scheme at 2.0.
- **References stay independent.** The Celia comparison uses this solver's own fine-grid solution, since the paper's profile exists only as a figure. Independence comes from the quadrature, hydrostatic and unit-gradient tests and from mass balance, which needs no reference.
- **One gate per phase.** `scripts/phase1-gate.lisp` to `phase5-gate.lisp` print every gate measurement, and work stopped at each gate until it passed.
- **A whole-branch review before each merge.** Both reviews (Phases 2-4, Phase 5) were self-reviews, since no second reviewer was used. The first found three defects, all fixed with tests: unreported mass balance for simulated ranges, helpers without tests, and the operator rebuilt at every solver iteration.

## Gate results

The gates of Phases 1 to 5 passed. Two items carry notes: the K₀ profile converges below second order, for an explained reason, and Phase 4's hysteresis run did not cross the transition, so Phase 5 repeated it. Phase 6 passed except for two items: the point source per cell on the coarser graded mesh, and the memory of the largest Phase 7 mesh (Phase 6, above).

| Phase | Gate item | Required | Measured | Result |
| --- | --- | --- | --- | --- |
| 1 | Gaussian on nearest-seed grids | Error below 3% at 1,600 cells, second order, effective diffusivity within 1% | 2.34%, order 1.95, effective diffusivity 1.0029 | Pass |
| 1 | Front isotropy | At the level of the published Voronoi result (1.62% at radius 49, 2.55% at 76) | 0.95% and 0.93% normalised anisotropy | Pass |
| 1 | Retardation | R = 1 + ρ\_b K\_d / θ | Within 0.036% for R from 1 to 10 | Pass |
| 1 | Mass conservation | Round-off | At most 1.7×10⁻¹³ | Pass |
| 1 | Implicit and explicit steps agree | Agreement where both are stable | 2.35% against 2.34% error | Pass |
| 2 | Steady profile around one producer | Matches the K₀ solution | 1.73% at 6,400 cells, falling with refinement at order 1.2-1.4 | Pass, with a note |
| 2 | Quorum switch | At the predicted density | 0.039% from the prediction | Pass |
| 2 | Calling-distance sensitivity | A table showing what the distance depends on | Simulated elasticities within 0.01 of theory | Pass |
| 3 | Range against water, with its K\_d sensitivity | Co-gated if the K\_d/θ sensitivity ratio exceeds 2 | Ratio at most 0.48 in all 12 cases | Hydration-gated |
| 4 | Critical water content with uncertainty | θ\_c over layouts and parameter sets | 0.244 ± 0.013 (Millington-Quirk), 0.232 ± 0.014, 0.304 ± 0.008; 20 layouts each | Pass |
| 4 | Hysteresis | Shown present or absent | Present in link density; transition not crossed | Pass, repeated in Phase 5 |
| 4 | Comparison with Ziadne et al. (2026) | Qualitative | Soil and moisture orderings agree | Pass |
| 4 | Péclet and Damköhler numbers per link | Reported | Damköhler median 5.4; Péclet zero without flow | Pass |
| 5 | Celia et al. (1990) infiltration | Mass-balance error below 0.1% | At most 1.5×10⁻⁸ | Pass |
| 5 | Phase 4 repeated with flow | θ\_c under flow, directional links, hysteresis | Onset at 10⁻⁴-10⁻³ µm/s; up to 84% one-way links; hysteresis present; Péclet median 0.007 to 1.5 | Pass |
| 6 | Gaussian in 3D | Error below 3% on the finest mesh, second order, effective diffusivity within 1% | 0.53% at 128,000 cells, orders 2.03 and 2.07, effective diffusivity 0.9988–0.9998 | Pass |
| 6 | Point source on graded meshes (restated 2026-12-09) | Band means within 1%; every cell within 2% beyond 4 h₀; nearer cells converge | g = 0.05: means within 0.09%, largest cell 1.53%. g = 0.1: means within 0.75%, largest cell 3.38% (1.78% out to 2 λ). Near the source the 95th percentile falls 12.8, 2.5, 0.75% as h₀ halves | Pass at g = 0.05; per cell fails at g = 0.1 |
| 6 | Steady exudation from a root (beside the gate) | Within 2% of the cylinder solution | Band means +0.37 to +0.59%, largest cell 1.44%, at g = 0.1 and 0.05 | Pass |
| 6 | Celia et al. (1990) infiltration in 3D | Front within 0.5 cm; mass error below 10⁻⁶ | Front at 50.44–50.65 cm on Voronoi meshes and 50.38–50.50 cm on boxes, against 50.38 cm; mass error at most 4.9×10⁻¹⁰ | Pass |
| 6 | Mass conservation; implicit and explicit steps agree | Round-off; agreement where both are stable | At most 6.8×10⁻¹⁴ (2.4×10⁻¹³ for the point source); same-step difference 0.09% against a 2.2% error | Pass |
| 6 | Cost table; the Phase 7 and 8 meshes fit | A table; every planned mesh fits in memory | 7 of 8 meshes built, peak memory up to 3.4 GB; 2 µm at g = 0.05 (1.04 million cells) needs about 7.6 GB, with 6.3–6.9 GB free | Table done; the largest mesh fails |

The gate scripts reprint every number: about 3 minutes for Phase 1 and about 90 minutes for Phase 5.

## Decisions

Where the plan was silent, I decided and logged the reason and the cost if wrong: 32 rulings in all. The two most likely to matter for the thesis are the assumed receiver threshold (2.4) and the single layout of the weather run (5.6), since replaced by five layouts in the three-day run. In Phase 6 it is the reading point (last row): values are read at cell centroids only on relaxed meshes.

| Ruling | Decision | Why | Cost if wrong |
| --- | --- | --- | --- |
| 2.4 | Receiver threshold set to the producer's autoinduction threshold, 70 nM (Fekete et al. 2010), marked as an assumption | No receiver-strain threshold was found | Calling distances scale with it: elasticity −0.4 to −0.9 |
| 2.5 | Root exudation per unit length of pixel-face perimeter | Keeps the source local and exact | A total-rate interface would need adding |
| 2.6 | IMEX Euler as the default scheme for signalling worlds | Strang splitting biased the steady state by 7-11%; steady range is a thesis quantity | Explicit reactions need dt × rate below 1; one keyword switches back |
| 2.7 | Quorum switch tested in a well-mixed population | The plan gives no geometry, and there the prediction is exact | A finite colony needs its own prediction |
| 2.8 | Calling distance defined from one induced 1,000 µm² patch | Smaller patches never reach 70 nM beyond their own edge | Absolute distances shift; signs and the steady-state irrelevance of K\_d do not |
| Gate 2.1 | K₀ item passed, with its below-second-order convergence reported as open | Error 1.7% and falling with refinement; the cause was later traced to the angular part | Phase 3 would inherit any undiagnosed error, about 2-4% |
| 3.0 | Every pool stored per litre of soil, water content as storage capacity | Drying then rescales nothing and the mass ledger is unchanged | Phase 2 numbers restated in soil units (equal at uniform water, tested) |
| 3.6 | Transition θ\* = where the range falls to half its wet value; elasticities by ±1% | The plan's "near the transition" had no definition | θ\* moves under another definition; the verdict does not (ratio at most 0.48) |
| 4.1 | Edges from the analytic calling distance; spanning of a weak component left to right; no wrap-around | Standard percolation choices | Finite-size θ\_c shifts by about 0.005 |
| 4.3 | Time-varying edges from tagged species; quorum feedback acts on the total | Exact, because transport is linear in the sources | None while transport stays linear |
| Stop | Stopped after Phase 4 until you confirmed Phase 5 | The plan says to confirm the Warwick deadline first | Idle time |
| 5.1 | The Celia reference is this solver's own 0.1 cm solution | The paper's fine-grid profile exists only as a figure | The front comparison is self-referential; other tests supply independence |
| 5.2 | Fixed-step comparisons halve a failed step and grow back to the nominal step | Without regrowth, one failure left the head form at dt/32 for good | A few steps at half size in the head-form rows |
| 5.3 | Flow-driven water content from steady rain on deep free-draining soil | The simplest flow-driven state, linking θ and flux one to one | Roots and layering, which vary both in space, are not covered |
| 5.4 | Signalling soil follows the hydraulic soil: porosity θ\_s, bulk density 2.65(1 − θ\_s) | Consistency, and it replaces two flagged defaults | Ranges differ from the Phase 3-4 tables at the same θ |
| 5.5 | Rain carries no signal; the weather (2 mm/h rain for 2 h, 4 mm/day evaporation) is a scenario | No literature value applies | Drying timing changes; the comparison with and without advection does not depend on it |
| 5.6 | Weather run: a 1.2 mm window with 12 patches about 350 µm apart | Spacing beyond the dry-phase range lets the network break and re-form | One layout and one seed; no ensemble |
| 5.7 | Advection only as implicit first-order upwind | Stable, monotone and consistent with the water balance | Numerical dispersion q·dx/2, which shortens upstream ranges most |
| 5.8 | A species moves with water if its free-water diffusivity is above zero | The Phase 3 convention for dissolved species | A dissolved species that does not diffuse would stay put; none exists |
| Gate 2d | The weather window driven by the top of a 30 cm column, replacing a fixed bottom head | The first design pinned the window's water content, so drying was never tested | One column, one weather sequence |
| F.1 | Flux-limited advection as Darwish & Moukalled TVD face values, solved implicitly by deferred correction; upwind stays the default | Keeps the upwind matrix and its monotone, conservative solve | 11–14 extra solves per step; a Newton solve of the limiter would need its Jacobian |
| F.3c.1 | With a root, the window's sides and bottom hold the column's pressure heads | A closed 1.2 mm window holds a third of a day's root uptake | The drawdown at the root is understated about 2.5-fold |
| F.3c.2 | One root takes the column's uptake per volume at the window's mid-depth, divided by the root length density | Consistent with the column by construction: 13.2 µm²/s on average, 41 at midday | The root length density comes from one study; uptake scales as its inverse |
| F.3c.3 | Transpiration 2 mm/day as a half-sine from 06:00 to 18:00; evaporation stays 4 mm/day | Together about FAO-56 mid-season potato demand; unchanged evaporation keeps the week runs comparable | A 2:1 split suits a partial canopy; a full canopy is transpiration-dominated (one setting changes it) |
| F.3c.4 | Patches within 30 µm of the root surface move radially out to just beyond it, the same in all three configurations | Keeps patches out of the root and the configurations paired | Layouts 2–5 differ from the week runs' by one or two patches |
| F.3c.5 | Root cells stay soil to Richards' equation, with no sink inside, and are walls for the signal | The sink sits at the root surface, as in single-root models | A small exchange of water with the root's interior, about 0.1% of the daily uptake |
| 6.1 | The tessellation protocol gains a cell point (two or three coordinates) and a spatial dimension; the 2D (x . y) position stays | Every 2D result stays bit-identical | Two position accessors coexist, and 3D code must use the cell point |
| 6.2 | In 3D, y stays depth (growing downward) and x and z are horizontal; boundaries gain front and back sides | Depth keeps its 2D axis, so the water-flow code needs no change | None for the physics; a convention to document |
| 6.3 | The exact 3D Voronoi mesh is built in Lisp by clipping each cell with bisector planes; the plan said to build it outside and import it | Exact volumes and face areas, graded meshes, no Python or C++ dependency, and invariants that tests can check | Clipping may be fragile for nearly degenerate seeds; the fallback is import through the protocol (voro++ or SciPy) |
| 6.5 | Time steps keep the Jacobi preconditioner; IC(0)/ILU(0) is the default only for steady states | Measured: it cuts iterations threefold but doubles their cost. Steady solves on graded meshes run 1.6–1.8 times faster with it; short steps run slower | Phase 7 root windows with 60 s steps would run 1.4–1.5 times faster with it (cost table); switching is one argument |
| 6.6 | A mesh the gate skips for lack of memory fails the memory verdict | The first run printed a pass while skipping the largest mesh | None; the measurements did not change |
| Review (2026-12-09) | Where a mesh's values are read is set when it is built: at the centroids for seeds relaxed by Lloyd's iteration, at the seeds otherwise (the default) | Reading at the centroid removes the grading bias on relaxed meshes, but more than doubles the error on raw ones | A relaxed mesh built without asking for centroids reads at its seeds, about 1.25% low at g = 0.1 |

Four process rulings sit beside these. Work stayed on branches in the existing tree, because the ASDF link points there. The plan's steps were broken down by hand, since it is not in task format. Gates were passed without waiting for review, as you asked. Final reviews were self-reviews, because a second agent runs only on request.

## Limits

The results of Phases 1 to 5 hold for a 2D slab of uniform soil with fixed biomass. Phase 6 gives the engine 3D meshes, but no signalling result has been rerun in 3D yet; that is Phase 7. The other large gaps are soil that varies in space, and a root's drawdown over its real spacing, since the weather window pins the soil 0.6 mm from the root.

**Assumed, not measured**

- The Phase 1–5 grid is a slab uniform in depth, so a patch acts as a column of producers. Real 3D patches give profiles that fall off faster. The 3D engine (Phase 6) removes this assumption, but the ranges reported above have not been recomputed with it.
- Biomass neither grows nor dies during a run.
- Only dissolved signal decays; sorbed signal is protected.
- Sorption is linear. The measured Freundlich exponent of 0.85 is taken as 1, and K\_d comes from an analogue (C10-HSL).
- The receiver threshold equals the producer's autoinduction threshold (ruling 2.4).
- The soil is rigid, with one retention curve for wetting and drying, no ponded water, and air at atmospheric pressure.
- Rain carries no signal; the weather, the degrader density (10⁹ per litre) and the column depth are scenario choices.
- The root exudate is a placeholder: no strigolactone K\_d or exudation flux was found.
- The sandy clay loam's saturated conductivity comes from the HYDRUS soil catalogue and was not confirmed in the checked secondary source.

**Numerical limits**

- Upwind advection adds dispersion of about q·dx/2, roughly 8% of D\_s at 20 µm cells and 1 µm/s. A van Leer limiter removes most of it (Flux-limited advection, above), but the weather and root runs still use upwind.
- Time stepping in the runs reported is first order: backward Euler, IMEX Euler and the sequential flow-transport coupling. The second-order schemes added in Phase 6 (:sbdf2, :tr-bdf2) were not used in them, and the flow-transport coupling is still first order.
- Explicit reactions need dt × rate below 1.
- One-cell sources make the K₀ error converge at order 1.2-1.4 rather than 2.
- Time steps use a Jacobi preconditioner. The incomplete factorisation added in Phase 6 cuts iterations about threefold, but saves time only in steady solves and long steps (ruling 6.5). CG iterations still grow with mesh size: 153 at 16,000 cells, 480 at 512,000.
- There is no local-equilibrium sorption mode, which would reproduce the analytic ranges directly and lift the explicit sorption step limit.
- On 3D meshes graded at g = 0.1, the point source still fails per cell beyond two decay lengths, where cells grow to 0.25–0.55 λ. Capping them at 0.25 λ fixes it.
- The meshed root surface adds a first-order error of +0.4 to +0.6% at a surface spacing of 0.1 R. It halves with the spacing.
- The largest planned Phase 7 mesh (2 µm at g = 0.05, 1.04 million cells) does not fit in the desktop's free memory.

**Not yet covered**

- Signalling results in 3D with realistic parameters (Phases 7 and 8), and imported root architecture (Phase 9).
- Layered or heterogeneous soil.
- Parameter ensembles beyond the three diffusivity relations and two K\_d values.
- Hysteresis at the settled cycle: by day 7 links per patch repeat to within 0.01 a day, but the hysteresis gap still shrinks by 0.005–0.011 a day.

The runs listed here before, a week of weather, flux-limited advection and root water uptake, are done (sections above). 3D was brought forward as Phase 6 (above); imported root architecture is now Phase 9, after the thesis.

## Sources

These are the papers the code cites for its algorithms and parameters. Every DOI below was checked against its Crossref record (title, authors, journal, volume, pages) on 2026-11-25, the roots and advection group on 2026-12-01, the 3D meshes and time integration group on 2026-12-09.

**Water flow and soil hydraulics**

- Celia, Bouloutas & Zarba (1990), A general mass-conservative numerical solution for the unsaturated flow equation, *Water Resources Research* 26(7):1483-1496, [doi:10.1029/WR026i007p01483](https://doi.org/10.1029/WR026i007p01483). The benchmark, the mixed form and the arithmetic face mean.
- van Genuchten (1980), A closed-form equation for predicting the hydraulic conductivity of unsaturated soils, *Soil Science Society of America Journal* 44(5):892-898, [doi:10.2136/sssaj1980.03615995004400050002x](https://doi.org/10.2136/sssaj1980.03615995004400050002x). The retention curve.
- Mualem (1976), A new model for predicting the hydraulic conductivity of unsaturated porous media, *Water Resources Research* 12(3):513-522, [doi:10.1029/WR012i003p00513](https://doi.org/10.1029/WR012i003p00513). The conductivity model.
- Carsel & Parrish (1988), Developing joint probability distributions of soil water retention characteristics, *Water Resources Research* 24(5):755-769, [doi:10.1029/WR024i005p00755](https://doi.org/10.1029/WR024i005p00755). Sandy clay loam parameters.
- Kavetski, Binning & Sloan (2001), Adaptive time stepping and error control in a mass conservative numerical solution of the mixed form of Richards equation, *Advances in Water Resources* 24(6):595-605, [doi:10.1016/S0309-1708(00)00076-2](https://doi.org/10.1016/S0309-1708%2800%2900076-2). Confirms the Celia soil and boundary heads.

**Diffusion in soil**

- Chou, Wu, Zeng & Chang (2012), *Water Resources Research* 48:W10539, [doi:10.1029/2011WR011653](https://doi.org/10.1029/2011WR011653). The comparison of tortuosity relations, and the Mullins-Sommers coefficients.
- Millington & Quirk (1961), Permeability of porous solids, *Transactions of the Faraday Society* 57:1200, [doi:10.1039/TF9615701200](https://doi.org/10.1039/TF9615701200). The θ^(10/3)/φ² relation.
- Papendick & Campbell (1981), Theory and measurement of water potential, *SSSA Special Publication* 9:1-22, [doi:10.2136/sssaspecpub9.c1](https://doi.org/10.2136/sssaspecpub9.c1). The 2.8 θ³ relation; Chou et al. date it 1980.
- Mullins & Sommers (1986), Characterization of cadmium and zinc in four soils treated with sewage sludge, *Journal of Environmental Quality* 15(4):382-387, [doi:10.2134/jeq1986.00472425001500040012x](https://doi.org/10.2134/jeq1986.00472425001500040012x). The paper Chou et al. cite for the quadratic relation; the attribution is theirs, and the code's function names keep the spelling "Sommer".

**Signalling chemistry**

- Fekete et al. (2010), *FEMS Microbiology Ecology* 72:22, [doi:10.1111/j.1574-6941.2009.00828.x](https://doi.org/10.1111/j.1574-6941.2009.00828.x). AHL production rates, Hill exponent, 70 nM threshold, hydrolysis rate.
- Hense et al. (2012), *Sensors* 12:4156, [doi:10.3390/s120404156](https://doi.org/10.3390/s120404156). AHL diffusivity in water.
- Wang & Leadbetter (2005), *Applied and Environmental Microbiology* 71:1291, [doi:10.1128/AEM.71.3.1291-1299.2005](https://doi.org/10.1128/AEM.71.3.1291-1299.2005). Soil biodegradation kinetics.
- Sheng et al. (2018), *RSC Advances*, [doi:10.1039/c7ra10421a](https://doi.org/10.1039/c7ra10421a). AHL sorption isotherms and kinetics.
- Klein et al. (2024), *Frontiers in Microbiology*, [doi:10.3389/fmicb.2024.1470469](https://doi.org/10.3389/fmicb.2024.1470469), citing Akiyama et al. (2010). Strigolactone half-life.
- Rial et al. (2018), *Phytochemical Analysis*, [doi:10.1002/pca.2796](https://doi.org/10.1002/pca.2796). Strigolactone activity below 10⁻¹⁰ M.

**Networks and comparison data**

- Mertens & Moore (2012), *Physical Review E* 86:061109, [doi:10.1103/PhysRevE.86.061109](https://doi.org/10.1103/PhysRevE.86.061109). The continuum percolation threshold.
- Gantner et al. (2006), *FEMS Microbiology Ecology* 56:188, [doi:10.1111/j.1574-6941.2005.00037.x](https://doi.org/10.1111/j.1574-6941.2005.00037.x). Observed calling distances on roots.
- Ziadne, Gafni & Paporisch (2026), *Pest Management Science*, [doi:10.1002/ps.71085](https://doi.org/10.1002/ps.71085). Signalling distances across soils and water contents.

**Roots and advection schemes**

- Darwish & Moukalled (2003), *International Journal of Heat and Mass Transfer* 46:599, [doi:10.1016/S0017-9310(02)00330-7](https://doi.org/10.1016/S0017-9310%2802%2900330-7). TVD face values on unstructured grids.
- van Leer (1974), *Journal of Computational Physics* 14:361, [doi:10.1016/0021-9991(74)90019-9](https://doi.org/10.1016/0021-9991%2874%2990019-9). The van Leer limiter.
- Feddes, Kowalik & Zaradny (1978), *Simulation of Field Water Use and Crop Yield*, Pudoc, Wageningen. The water-stress response of root uptake.
- Šimůnek et al., HYDRUS-1D technical manual, version 4.17 (eq. 2.7, Table 12.7). The Feddes scheme as implemented, with its potato entry.
- Slama et al. (2019), *Water* 11:425, [doi:10.3390/w11030425](https://doi.org/10.3390/w11030425). The potato Feddes parameters.
- Jackson et al. (1996), *Oecologia* 108:389, [doi:10.1007/BF00333714](https://doi.org/10.1007/BF00333714). Root depth profiles; crops β = 0.961 (Table 1).
- Gardner (1960), *Soil Science* 89:63, [doi:10.1097/00010694-196002000-00001](https://doi.org/10.1097/00010694-196002000-00001). Steady flow of water to a root.
- de Jong van Lier et al. (2008), *Vadose Zone Journal* 7:1065, [doi:10.2136/vzj2007.0083](https://doi.org/10.2136/vzj2007.0083). Root uptake through the matric flux potential.
- Vos & Groenwold (1986), *Plant and Soil* 94:17, [doi:10.1007/BF02380587](https://doi.org/10.1007/BF02380587). Potato root length density (abstract only read).
- Allen et al. (1998), FAO Irrigation and Drainage Paper 56, *Crop Evapotranspiration*, Table 12. Potato crop coefficients.

**3D meshes and time integration**

- Lloyd (1982), Least squares quantization in PCM, *IEEE Transactions on Information Theory* 28(2):129–137, [doi:10.1109/TIT.1982.1056489](https://doi.org/10.1109/TIT.1982.1056489). The iteration that moves each seed to its cell's centroid.
- Gersho (1979), Asymptotically optimal block quantization, *IEEE Transactions on Information Theory* 25(4):373–380, [doi:10.1109/TIT.1979.1056067](https://doi.org/10.1109/TIT.1979.1056067). Why a density of h⁻⁵ keeps the grading in 3D.
- Du, Faber & Gunzburger (1999), Centroidal Voronoi tessellations: applications and algorithms, *SIAM Review* 41(4):637–676, [doi:10.1137/S0036144599352836](https://doi.org/10.1137/S0036144599352836). Centroidal Voronoi meshes and how to build them.
- Bank et al. (1985), Transient simulation of silicon devices and circuits, *IEEE Transactions on Computer-Aided Design of Integrated Circuits and Systems* 4(4):436–451, [doi:10.1109/TCAD.1985.1270142](https://doi.org/10.1109/TCAD.1985.1270142). The TR-BDF2 scheme.
- Ascher, Ruuth & Wetton (1995), Implicit-explicit methods for time-dependent partial differential equations, *SIAM Journal on Numerical Analysis* 32(3):797–823, [doi:10.1137/0732037](https://doi.org/10.1137/0732037). IMEX Euler and SBDF2.
- Bolley & Crouzeix (1978), Conservation de la positivité lors de la discrétisation des problèmes d'évolution paraboliques, *RAIRO Analyse numérique* 12(3):237–245, [doi:10.1051/m2an/1978120302371](https://doi.org/10.1051/m2an/1978120302371). No second-order linear method stays positive at every step size.
