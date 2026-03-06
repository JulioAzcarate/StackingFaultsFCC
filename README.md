# Stacking Faults Simulation with abTEM and ASE

This project provides tools to generate atomic structures of FCC metals (specifically Silver, Ag) containing stacking faults and simulate their High-Resolution Transmission Electron Microscopy (HRTEM) images using `abTEM`.

## Description

The script `StackingFaults.py` allows for the creation of atomic models consisting of:
1.  **FCC Metal Layers**: Configurable stacking sequences (A, B, C) to model perfect crystals, stacking faults, or twin boundaries.
2.  **Amorphous Substrate**: A generated amorphous carbon layer to simulate experimental support grids.

It utilizes the **ASE (Atomic Simulation Environment)** for manipulating atomic structures and **abTEM** for performing multislice simulations to generate simulated HRTEM images, including the application of Contrast Transfer Functions (CTF) and noise.

## Dependencies

*   Python 3
*   NumPy
*   Matplotlib
*   ASE (Atomic Simulation Environment)
*   abTEM

## Key Features

*   **`create_layer(layer_type, ...)`**: Generates a single (111) plane of Ag atoms with specific lateral shifts corresponding to A, B, or C positions.
*   **`create_amorphous(box)`**: Generates a block of amorphous carbon by randomizing a diamond lattice.
*   **`crear_estructura(sequence, ...)`**: Assembles the full atomic model by stacking layers according to the provided `sequence` string (e.g., `'ABCABC'`) and placing them on top of an amorphous substrate.
*   **`simular_imagen(muestra, ...)`**: Performs the HRTEM simulation. It calculates the exit wave using the multislice method, applies the microscope's CTF, and adds Poisson noise.

## Microscope Configuration

The code is pre-configured with parameters approximating a **Tecnai G2 F20** microscope:
*   **Energy**: 200 keV
*   **Cs**: 0.5 mm
*   **Cc**: 1.0 mm
*   **Defocus**: Scherzer defocus (default)

## Usage Example

You can import the functions into your own script or Jupyter Notebook:

```python
import matplotlib.pyplot as plt
from StackingFaults import crear_estructura, simular_imagen

# 1. Define the stacking sequence (e.g., a Twin Boundary)
# Normal FCC is ABCABC... Twin could be ABCBA...
sequence = "ABCBA"

# 2. Create the atomic structure
# z_amorphous: Thickness of the carbon support in Angstroms
# tamano: Repetitions of the unit cell in x and y
structure = crear_estructura(sequence, z_amorphous=10, tamano=(8, 8))

# 3. Simulate the HRTEM image
exit_wave, image_wave, noisy_wave = simular_imagen(structure)

# 4. Visualize the results
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 5))
image_wave.show(ax=ax1, title="Ideal Image")
noisy_wave.show(ax=ax2, title="Noisy Image")
plt.show()
```

## Notes

*   The default element is Silver (Ag) with a lattice constant of 4.09 Å.
*   The amorphous carbon generation uses a randomized displacement method based on a diamond lattice.