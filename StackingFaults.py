
import numpy as np
import matplotlib.pyplot as plt
import abtem
from abtem.transfer import CTF, scherzer_defocus, point_resolution, energy2wavelength
from ase.build import fcc111
from ase.geometry import wrap_positions
import ase


# Definir el elemento y la constante de red
element = 'Ag'
lattice_constant = 4.09  # Constante de red del Al

# Crear una capa tipo A (111)
vacuum = 0.0  
interplanar_distance = lattice_constant / np.sqrt(3)


def create_layer(layer_type, size=(1, 1, 1), vacuum=0.0):
    slab = fcc111(element, size=size, vacuum=vacuum, orthogonal=True)
    positions_A = slab.get_positions()
    L = lattice_constant * (1 / np.sqrt(2))

    if layer_type == 'A':
        positions = positions_A.copy()
    elif layer_type == 'B':
        positions = positions_A.copy()
        positions[:, 0] += L * (1/2)
        positions[:, 1] += L * (np.sqrt(3) / 6)
    elif layer_type == 'C':
        positions = positions_A.copy()
        positions[:, 0] += L * (1/2)
        positions[:, 1] -= L * (np.sqrt(3) / 6)
    
    positions[:, 2] = 0  # Asegurar que Z=0 para cada capa
    layer = slab.copy()
    layer.set_positions(positions)
    return layer


def create_amorphous(box):
    x, y, z = box
    substrate = ase.build.bulk("C", cubic=True)

    # # repeat diamond structure
    substrate = substrate * (30, 30, 30)

    # displace atoms with a standard deviation of 50 % of the bond length
    bl = 1.54  # Bond length
    rng = np.random.default_rng(seed=10)
    substrate.positions[:] += rng.normal(size=(len(substrate), 3)) * 0.5 * bl

    # Definir la caja (por ejemplo, un cubo)
    box_min = np.array([0, 0, 0])  # Esquina inferior de la caja
    box_max = np.array([x, y, z])  # Esquina superior de la caja

    # Filtrar átomos que están dentro de la caja
    mask = np.all((substrate.positions >= box_min) & (substrate.positions <= box_max), axis=1)
    filtered_positions = substrate.positions[mask]
    num_atoms = filtered_positions.shape[0]

    # print(filtered_positions.shape)

    new_substrate = ase.Atoms('C'*num_atoms, positions=filtered_positions)
    
    return new_substrate




def crear_estructura(sequence, z_amorphous=0 ,tamano=(8, 8),vacuum=0.0):
    all_layers = []
    current_z = 0.0
    size = (tamano[0], tamano[1], 1)

    for layer_type in sequence:
        layer = create_layer(layer_type, size, vacuum)
        positions = layer.get_positions()
        positions[:, 2] += current_z
        layer.set_positions(positions)
        current_z += interplanar_distance
        all_layers.append(layer)

    combined_structure = all_layers[0]
    for layer in all_layers[1:]:
        combined_structure += layer

    # shift nanoparticle in the z-direction

    z = z_amorphous

    combined_structure.positions[:, 2] += z + 1.5

    # Ajustar la celda de la estructura combinada
    combined_cell = combined_structure.get_cell()
    combined_cell[2, 2] = len(sequence) * interplanar_distance + z
    combined_structure.set_cell(combined_cell)


    cell_x = combined_structure.cell.cellpar()[0]  # Longitud de la celda en x
    cell_y = combined_structure.cell.cellpar()[1]  # Longitud de la celda en y
    box_size = [cell_x, cell_y, z]

    amorfo = create_amorphous(box_size)

    combined_structure += amorfo

    
    # Envolver las posiciones dentro de la celda
    wrapped_positions = wrap_positions(combined_structure.get_positions(), combined_structure.get_cell())
    combined_structure.set_positions(wrapped_positions)
    
    return combined_structure







#------------------------------------------------------------------------------------

# ## Seteo de la CTF

# Condiciones de un microscopio Tecnai G2 F20
# Energia en eV, el resto en Å

energy=200e3           # eV
Cs = 0.5               # 0.5 mm
Cc = 1.0                 # 1 mm
dE = 0.7               # eV
dI = 0.5                 # ppm
dV = 0.5                 # ppm

# ----------------------------------------
# as abTEM use Å, unit convertion is nedeed
cs = -Cs * 1e-3 * 1e10    # in Å
cc = Cc * 1e-3 * 1e10    # in Å
# ----------------------------------------

focal_spread = cc * np.sqrt( 4*(dI*1e-6)**2 + (dE/energy)**2 + (dV*1e-6)**2 )

ctf = CTF(Cs=cs, energy=energy)
ctf.defocus = scherzer_defocus(cs, ctf.energy)
ctf.point_res = point_resolution(cs, ctf.energy)
ctf.long = energy2wavelength(ctf.energy)

ctf = CTF(
    energy = energy,
    focal_spread = focal_spread, # Å
    defocus = ctf.defocus, # Å
    Cs = cs, # Å
    #semiangle_cutoff = 20, # mrad <--- Apertura Objetivo
    #rolloff=5,             # mrad <--- Suaviza la Apertura 
    angular_spread=1.5,
    # gaussian_spread=1,
)




#-----------------------------------------
# ## simulación de imagen

# %%
def simular_imagen(muestra, defocus=scherzer_defocus(cs, ctf.energy)):
    #creamos el potencial
    potential = abtem.Potential(muestra, 
                      gpts=512, 
                      slice_thickness=0.5, 
                      parametrization='kirkland', 
                      projection='infinite')
    potential.sampling
    
    #multislice
    wave = abtem.PlaneWave(energy=energy)
    exit_wave = wave.multislice(potential)
    #ctf con defoco variable
    ctf.defocus = defocus
    image_wave = ctf.apply(exit_wave).intensity()
    #agrergar ruido
    noisy_wave = image_wave.poisson_noise(dose_per_area=1e4)

    return exit_wave, image_wave, noisy_wave


