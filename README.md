
# Gas-Turbine Combustor Design Tool

An interactive MATLAB program for preliminary, one-dimensional/empirical design calculations and geometric visualization of an aircraft gas-turbine **main combustor**, **afterburner**, or both. The workflow follows the main-burner and afterburner procedures identified in the source code as Sections 9.2 and 9.3, with default values taken from the corresponding worked examples in *Aircraft Engine Design*, 2nd edition.

> **Scope:** This is a preliminary design and sizing tool. It is not a CFD solver, detailed reacting-flow simulation, combustor performance certification tool, or substitute for experimental validation and detailed mechanical/thermal design.

## Short project description

Interactive MATLAB tool for preliminary gas-turbine main combustor and afterburner design. Calculates diffuser sizing, air distribution, liner and hole geometry, swirlers, flameholders and finite-rate WSR kinetics, then generates 2-D/3-D visualizations and MAT, CSV and TXT design reports.

## Contents

| File | Responsibility |
|---|---|
| `Combustor_Design.m` | Public entry point; selects the design mode, coordinates the workflow, and launches the saved-results 3-D view. |
| `CombustorCore.m` | Shared constants and unit conversions, interactive input/cache, annulus calculations, cooling-air relations, jet-hole sizing, hole-spacing checks, feasibility tests and redesign support. |
| `CombustorMain.m` | Main-combustor workflow, station-flow relations, diffuser, air partitioning, liner sizing, swirlers, secondary/dilution holes, primary-zone kinetics and meridional geometry. |
| `CombustorAfterburner.m` | Afterburner workflow, diffuser and mixer estimates, vee-gutter flameholders, combustion kinetics, blowout calculations, optional no-mix design and afterburner geometry. |
| `CombustorPlot.m` | 2-D plots, geometry/layout figures, result-property panels and PNG figure export. |
| `CombustorExport.m` | Saves the result structure, geometry coordinates and text report. |
| `CombustorGeometry3D.m` | Revolves the 2-D meridional geometry into interactive 3-D annular views, including cutaway views and hole/flameholder features. |
| `README.md` | Project documentation. |

The refactor groups related routines into MATLAB classes with **static methods**. The design workflow and calculation sequence are retained from the supplied source; the purpose of this version is code organization and maintainability rather than changing the physical model.

## Requirements

- MATLAB with `classdef` support.
- The seven `.m` files must remain together in the same folder, or that folder must be added to the MATLAB path.
- The program uses standard MATLAB numerical, plotting and file-I/O functionality. The source also uses `matlab.lang.makeValidName`.
- No external toolbox is intentionally required by the documented workflow. If a MATLAB release does not provide a function used by the source, that release may require an adjustment.

## Installation and execution

1. Download and extract the project folder.
2. Keep all seven `.m` files together.
3. Set the folder as MATLAB's Current Folder, or add it to the MATLAB path.
4. Run:

```matlab
Combustor_Design
```

The program asks which configuration to design:

```text
1 = Main burner only
2 = Afterburner only
3 = Main burner and afterburner
```

Press **Enter** at a numeric prompt to accept its displayed default. The defaults are based on the book example values embedded in the source code. Entered and calculated quantities are handled internally in SI units; prompts identify the expected units.

### 3-D geometry view

After a design has been run and `Combustor_Results.mat` has been created, launch the saved geometry view with:

```matlab
Combustor_Design('3d')
```

The program asks for the revolution angle. Alternatively, supply it directly in degrees:

```matlab
Combustor_Design('3d', 270)
```

Valid angles are greater than 0 and less than or equal to 360 degrees. A 360-degree view shows the complete annular geometry; smaller angles provide cutaway views. The 3-D mode reads the previously saved `Combustor_Results.mat` file and does not rerun the design calculations.

## Design workflow and calculations

### 1. Main combustor

The main-burner workflow is organized into the following stages (the equation and section references below are those annotated in the source code):

1. **Design-point station data:** Reads mass flow rates, total/static pressures and temperatures, annulus areas, mean radii and Mach number at the relevant stations. Annulus height and inner/outer radii are calculated from area and mean radius.
2. **Casing layout:** Selects one of the two predefined outer-casing layouts or accepts a custom radius. Calculates the reference annulus geometry and approximate number of fuel nozzles using Eq. (9.105).
3. **Diffuser:** Calculates area ratio, required diffuser efficiency from the allocated pressure loss, diffuser length, axial length and total-pressure loss (Eqs. 9.61–9.68). Splitter plates can be specified.
4. **Air partitioning:** Calculates overall and primary-zone equivalence ratios, maximum temperature rise, gas temperature, primary/secondary/cooling/dilution air fractions and liner-cooling requirement (Eqs. 9.88–9.101). Film and transpiration/effusion cooling options are provided.
5. **Dome and liner sizing:** Estimates optimum liner-height ratio, liner height and liner radii, and checks the primary-zone stirring pressure requirement (Eq. 9.109).
6. **Primary-zone swirlers:** Sizes the swirler flow area and related vane/annulus geometry from the selected vane angle, hub radius, nozzle count and flow conditions. The report includes vane chord, solidity, axial length and pitch information.
7. **Secondary holes:** Calculates jet penetration and hole dimensions, estimates the required hole count, distributes holes between inner and outer liner walls, and checks circumferential spacing. If the arrangement is infeasible, the program guides the user through parameter changes and reruns the design while retaining other accepted inputs.
8. **Dilution holes:** Calculates dilution-jet penetration, hole dimensions and hole count, and estimates dilution-zone and transition-duct lengths (Eqs. 9.117–9.120).
9. **Primary-zone chemistry:** Optionally evaluates a well-stirred-reactor (WSR) model using the finite-rate reaction mechanism included in the source (Eq. 9.19 and Table 9.3 references).
10. **Geometry construction:** Builds the 2-D meridional representation of the casing, liner, transition duct, dome, swirler, nozzle and hole rows.

### 2. Afterburner

The afterburner workflow includes:

1. **Station data:** Reads core-stream and bypass-stream mass flow, total/static conditions, Mach numbers, areas, mixed-flow conditions, fuel flow, target station-7 pressure and geometry limits. When a main-burner result is available, the station-4 equivalence ratio, mass flow and temperature-rise scale are taken from it; otherwise, the user supplies them.
2. **Afterburner diffuser:** Determines annular geometry, area ratio, diffuser sizing and pressure-loss quantities between stations 6A and 6.1 (Eqs. 9.122–9.128).
3. **Mixer estimate:** Calculates core/bypass velocity and density ratios, shear-layer growth rate and an estimated mixing length (Eqs. 9.52–9.58). Mixer length remains an explicit design input.
4. **Vee-gutter flameholders:** Sizes wake and gutter geometry, number of rings, channel height, flame-spread length and recirculation residence time (Eqs. 9.129–9.137).
5. **Ignition and blowout:** Evaluates the WSR chemical-kinetics model and blowout residence-time estimate, then uses the result in the flameholder sizing checks.
6. **Pressure loss and station 7:** Calculates wet/dry total-pressure-loss estimates and solves for the subsonic station-7 Mach number and associated static state, critical area and stream thrust.
7. **Optional no-mix configuration:** Offers an alternate no-mix afterburner calculation and associated geometry.
8. **Geometry and kinetics sweep:** Builds the afterburner meridional geometry and calculates a residence-time sweep of WSR conversion and temperature.

### 3. Chemical-kinetics model

The shared kinetics routines are housed in `CombustorAfterburner.m` and are used by both combustor workflows. They define the species and reaction mechanism, parse reaction sides, construct fresh/burned/hot-start compositions, assemble the reactor state, integrate the species-rate equations, and evaluate ignition, conversion, blowout and residence-time sweeps. The source comments specify that the tabulated mechanism uses forward rates with reverse reactions neglected.

## Inputs and defaults

The program is interactive. The exact prompts depend on the selected mode and on earlier answers. The main input groups are:

| Design area | Main input groups |
|---|---|
| Main burner | Station 3.1, 3.2 and 4 flow/thermodynamic data; annulus areas and radii; casing layout; diffuser efficiency and splitter count; primary-zone equivalence ratio and combustion-efficiency target; liner-metal and cooling-air temperatures; cooling type; swirler hub radius and vane angle; secondary/dilution hole parameters; optional WSR calculation. |
| Afterburner | Stations 6, 16, 6A and 6.1 flow/thermodynamic data; afterburner fuel flow and exit total temperature; outer-radius limit; recirculation ratio; diffuser parameters; mixer length and shear-layer growth constant; wake-width ratio; number of vee-gutter rings; flame-spread angle; optional no-mix design and blowout residence time. |

Defaults reproduce the example-oriented starting point embedded in the original code. They are starting values, not universal recommended design values. Check every input against the engine cycle, fuel, operating envelope and design constraints being studied.

## Generated outputs

A normal design run generates the following in MATLAB's current working directory:

| Output | Contents |
|---|---|
| `Combustor_Results.mat` | MATLAB structure `R`, containing the selected design inputs, calculated results, report text, geometry data and (where applicable) kinetics, diffuser-grid and no-mix results. This file is also the input to the standalone 3-D view. |
| `Combustor_Geometry.csv` | Geometry coordinates in millimetres. Columns are `burner`, `part`, `x_mm` and `r_mm`; each row is a point on a named meridional geometry component. |
| `Combustor_Report.txt` | Text report of the main-burner and/or afterburner design calculations and scalar properties. |
| `Combustor_Figures/` | PNG exports of generated figures, at 200 dpi, with an adjacent property panel listing the corresponding inputs and calculated quantities. |
| MATLAB figure windows | Interactive 2-D design plots and, when requested, 3-D revolved geometry views. |

The CSV contains meridional profile points, not a watertight 3-D CAD model. The 3-D geometry is generated for visualization within MATLAB.

## Code organization

All grouped modules are classes with static methods. For example:

```matlab
CombustorMain.design_main_burner()
CombustorAfterburner.design_afterburner(R)
CombustorPlot.plot_results(R)
CombustorExport.export_results(R)
CombustorGeometry3D.draw_3d_views(R, 270)
```

The public interface is `Combustor_Design`; the methods above are internal building blocks and can also be called directly when a compatible result structure is supplied. Shared numerical utilities and input handling belong in `CombustorCore` to avoid duplicating them across the burner modules.

## Modelling assumptions and limitations

The assumptions and caveats below are explicitly reflected in the source comments and generated report; they should be considered when interpreting results:

- The calculations are preliminary design correlations and control-volume/empirical estimates, not a spatially resolved CFD solution.
- The chemical mechanism uses the forward rates tabulated in the source; reverse reactions are neglected.
- The gas-temperature closure uses the linear relation identified in the source as Eq. (9.23).
- The afterburner mixing-length estimate is approximate; the code notes that complete mixing may require a substantially longer mixer and therefore treats mixer length as an input.
- The source uses Eq. (9.56) as printed and notes that the worked growth value in the book is approximately half of that result.
- For diffuser area ratios of 4 or greater, the dump section is not automatically sized; the flat-wall length is used as an approximation.
- The optional no-mix afterburner and flameholder calculations retain the simplifying assumptions and correlations documented in the source.
- The results depend on the selected design-point data, empirical coefficients, fuel surrogate and simplified gas-property treatment. Independent engineering checks are required before using dimensions or performance estimates in hardware.

## Validation status

This modular package was created by reorganizing the supplied MATLAB source into grouped static-method classes and qualifying inter-module calls. The code has **not** been runtime-verified in MATLAB in the current environment. Before relying on it, run the default example, compare key outputs with the source book/example, test edge cases and inspect the generated figures and files. Numerical agreement should be established independently for the particular design case.

## Suggested workflow

1. Run the default example to understand the prompts and generated outputs.
2. Replace the example defaults with a consistent engine-cycle design point.
3. Review the air fractions, pressure-loss allocations, hole feasibility and flameholder blowout checks.
4. Inspect the 2-D plots and 3-D cutaway geometry.
5. Compare the report and key sizing results against independent calculations and applicable design references.
6. Archive the input/result MAT file together with the report and figures for traceability.

## License and attribution

No license or redistribution terms are specified in the supplied source. Add an appropriate license and complete bibliographic attribution for the referenced textbook before publishing or redistributing the project. Verify permissions for any reproduced tables, reaction data or textbook-derived material.
