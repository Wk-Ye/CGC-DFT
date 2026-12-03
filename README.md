# CGC-DFT
This desktop application implements Coarse-Grained Cluster Density Functional Theory (CGC-DFT) calculations for studying interfacial fluid microstructure distributions. It guides the user through fluid structure parameters, environment parameters and a distance grid, runs `CGC_SOLVERENGINE.cfg` with a live progress monitor, and writes `Obj.dat`, `Env.dat` and `Result.dat` together with embedded charts.

The basic principle for CGC-DFT can be found from "W. Ye, et al. Chemical Engineering Science, 2026, xxxx".


![Environment parameters]

---

## 1. Requirements

- Windows 10 / 11 (recommended), Python 3.9 or newer (Python is **not** required for the Windows executable)
- Python packages:
  - `numpy`
  - `matplotlib`

Install dependencies:

```bat
pip install -r configurations.cfg
```


## 2. Launch


Run `CGC-DFT.exe` (extracted from `CGC-DFT.part1.rar` and `CGC-DFT.part2.rar`). It is a self-contained one-file build; Python does not need to be installed. Place the `.exe` in a writable folder (for example `D:\CGC-DFT\`). On first launch it creates `lib\` next to the executable and seeds it with `water.lib`.

The one-file build extracts its runtime files into the working directory. Launch it from its own folder, or use the included `run_exe.bat` (it changes to the executable folder first).

Outputs are written **next to the .exe**:

- `Obj.dat`
- `Env.dat`
- `Result.dat`
- `lib\<fluid>.lib`

The icon embedded in the executable is `ICON.ico`.


> **Important:** the application writes/updates `Obj.dat`, `Env.dat` and `Result.dat` in its own folder, and writes `.lib` files to `lib/`. Back up important files before placing the application next to existing data. Existing `.lib` / `.dat` files in `lib/` are never deleted.

## 3. Workflow

| Step | Page | Purpose |
|---|---|---|
| 1 | Parameter Setup | Load a `.lib` / `.dat` fluid file from `lib/`, or create a new dataset |
| 2 | Fluid Structure Parameters | Sub-section 1: number of microstructures N; sub-section 2: seven structural properties |
| 3 | Environment Parameters | Interface parameters, electrolyte environment and charge neutrality check |
| 4 | Calculation Options | Distance bounds, precision and initial dielectric constant |
| 5 | Calculation | Live monitor, run log, results charts and energy details |
| 6 | File Browser | Browse and preview all input/output files |

Every page has **Continue** and **Exit** at the bottom; from page 2 onward there is also **Back**. The left sidebar switches between unlocked workflow pages. The File Browser is always available.

### 3.1 Create a new fluid dataset

Click **+ New Data File**, enter an English name (letters, digits, underscore or hyphen; must start with a letter; up to 32 characters), then click **Create**. Back on Parameter Setup, click **Continue** to enter the fluid structure parameters.

### 3.2 Fluid Structure Parameters (count + properties)

The **Fluid Microstructure Count** and **Structural Properties** sections belong to the same page:

- Enter a positive integer N. Clusters are named W1 … WN automatically.
- Enter seven comma-separated properties. Each field must contain exactly N values:

| Property | Meaning | Unit |
|---|---|---|
| `μ` | Dipole moment | Debye |
| `α` | Polarizability | a.u. |
| `d0` | Cluster size | Å |
| `S⊥` | Vertical projection area | Å² |
| `S∥` | Parallel projection area | Å² |
| `εr,i` | Structural dielectric constant | — |
| `E_base` | Relative energy | kJ/mol |

A field with the wrong number of values turns red; the footer shows **Parameter input incomplete**. When everything is correct, the footer turns green (**Parameter input complete**) and the Continue button becomes green. On Continue:

- `lib/<fluid>.lib` is written;
- `Obj.dat` is generated in the working directory.


### 3.3 Environment Parameters

**Interface Parameters** are normally obtained from an external program (VASP, MD, etc.). Only the scalar interface terms are entered here: σ, D, k, A, K_bm, d_eq, E_ext and T. The structural quantities α, d0 and S⊥ are **not duplicated** on this page; they are taken from Fluid Structure Parameters and written to `Obj.dat` / the `.lib` file there.

**Electrolyte Environment** contains ion concentrations, absolute ion charges and the total fluid concentration. The charge balance is evaluated continuously:

```
Σ C⁺z⁺ = C_cation × charge_cation
Σ C⁻z⁻ = C_anion × charge_anion
```

If the two totals differ, the page shows **Charge imbalance** and a warning appears on Continue. The user can go back and correct the values or continue deliberately.

### 3.4 Calculation Options

- Distance points start at the lower bound and increase by the precision.
- No point exceeds the upper bound.
- The internal grid is not listed; the page shows only the number of points and the range.
- The initial dielectric constant defaults to 78.5.

Example: lower 1 Å, upper 20 Å, precision 0.5 Å → 39 points.

### 3.5 Calculation

Before every distance point, `Env.dat` is updated with the current `d_input` and `epsilon_r_initial`. The page reports:

- current point / total points;
- SCF iteration, current εr and convergence;
- progress percentage and a timestamped log;
- errors and warnings (invalid parameters, no mass-balance solution, non-convergence, etc.).

When the run finishes:

- `Result.dat` is written;
- the **Results** tab shows εr(d) and the cluster distribution;
- the detail table lists U_i, P_i·S_i, E_total and X_i for a selectable distance;
- charts can be exported as PNG;
- **View result file** opens the File Browser with `Result.dat` selected.

## 4. File formats

### 4.1 Structure data (`Obj.dat` / `*.lib`)

```python
clusters = ['W1', 'W2', 'W3', 'W4', 'W5']
E_base = [0, -6.474, -12.95, -19.423, -25.898]
mu = [2.633, 5.512, 5.95, 5.563, 8.471]
alpha = [8.507, 19.132, 29.874, 40.11, 50.61]
d0 = [1.962, 3.021, 3.852, 4.189, 4.168]
SII = [130, 266.3, 513.5, 703.3, 726.7]
S_I = [119.3, 272.3, 470.9, 656, 793.1]
epsilon_r_i = [0.58, 26.812, 24.777, 11.178, 118.424]
```

- `SII`: parallel projection area S∥ (Å²)
- `S_I`: vertical projection area S⊥ (Å²)
- `E_base`: relative energy (kJ/mol)
- `mu`: dipole moment (Debye)
- `alpha`: polarizability (a.u.)
- `d0`: cluster size (Å)

### 4.2 Environment data (`Env.dat`)

```python
sigma = 0.65219      # e/Å^2
D = 22.261           # Morse potential
k = 1.031
A = -0.993           # Born-Mayer potential
K_bm = 1.317
d_eq = 2.759         # Å
Eext = 0.33          # V/Å
T = 298              # K

C_cation = 1000      # mol/m^3
charge_cation = 1
C_anion = 1000       # mol/m^3
charge_anion = 1
C_total = 55.5       # mol/L

d_input = 20         # Å
epsilon_r_initial = 78.5
```

### 4.3 Results (`Result.dat`)

`Result.dat` contains:

1. `d` and `epsilon_r` for every distance point;
2. for every distance point, each cluster's:

```
cluster   E_base   U_i   P_i*S_i   E_total   S_i   X_i   C_i
```

where:

- `U_i`: dipole interaction (kJ/mol)
- `P_i*S_i`: non-dipole contribution (kJ/mol)
- `E_total`: total energy (kJ/mol)
- `S_i`: thermodynamic average projection area (Å²)
- `X_i`: cluster mole fraction
- `C_i`: cluster concentration (mol/L)

## 5. Directory layout

```
CGC_SOLVERENGINE.cfg       Calculation core (original CGC-DFT equations + callbacks/cancel/Result.dat)
README.md          This document
requirements.txt   Python dependencies
ICON.ico           Application / taskbar icon
ICON.png           Rounded icon used in the sidebar
lib/
  water.lib        Example water-cluster data
Obj.dat            Current structure data (generated/updated by the app)
Env.dat            Current environment data (generated/updated by the app)
Result.dat         Latest complete calculation result
```

## 6. Notes

- `CGC_SOLVERENGINE.cfg` is the calculation core and is still normal Python source and can be run directly:

  ```bat
  python CGC_SOLVERENGINE.cfg --obj Obj.dat --env Env.dat --d 5 --out Result.dat
  ```

- Charge neutrality is a warning, not a hard block; non-physical systems can still be run deliberately.
- A distance point that does not converge within the iteration limit is marked `NOT converged` in `Result.dat` and in the log.
- If matplotlib is missing, the calculation and `Result.dat` still work, but the chart area reports that charts are unavailable.
- Any number of `.lib` / `.dat` structure files can be placed in `lib/`; the browser lists and searches them automatically.

## 7. FAQ

**Continue does nothing?**  
Read the footer message. Red/orange text identifies the missing or inconsistent parameter.

**A charge-neutrality warning appears?**  
The cation and anion charge totals differ. Correct the concentrations/charges or confirm to continue deliberately.


**How do I add a new fluid database entry?**  
Put a `.lib` or `.dat` file in the `Obj.dat` format into `lib/`, then click **Refresh** on Parameter Setup.

## 8. Rebuilding the EXE

With PyInstaller installed:

```bat
pyinstaller --noconfirm --clean --onefile --windowed --noupx ^
  --runtime-tmpdir "." ^
  --name CGC-DFT --icon ICON.ico ^
  --add-data "CGC_SOLVERENGINE.cfg;." ^
  --add-data "lib\water.lib;lib" ^
  "CGC-DFT-GUI.py"
```

The result is `dist\CGC-DFT.exe`. The icon embedded in the executable is `ICON.ico`; the sidebar logo is embedded in the Python source as a base64 PNG, so no runtime icon files are needed.


For diagnostics, either executable also accepts:

```bat
CGC-DFT.exe --self-test
```

This runs the complete 39-point water example and writes `self_test.log` next to the executable. 

---

CGC-DFT v1.0 · Calculation core based on Wenkai Ye's CGC-DFT model (2026-12-03) and is licensed under the MIT License. Source coding is also provided in the `source\Version1.0-CGC-DFT.py`. Application (or any possible modifications) of CGC-DFT in any published work, presentation, or distributed code is encouraged to mandate citation of the original CGC-DFT paper, "W. Ye, et al. Chemical Engineering Science, 2026, xxxx". 


Copyright © [2026] Wenkai Ye. 
