import numpy as np
import matplotlib.pyplot as plt
from numba import njit, prange
import os

@njit(inline='always')
def local_solver(u1, u2, s, h):
    """
    Godunov-based local solver for the Eikonal equation: 
    |grad T| = s
    """
    if abs(u1 - u2) < s * h:
        return (u1 + u2 + np.sqrt(2.0 * (s * h)**2 - (u1 - u2)**2)) * 0.5
    else:
        return min(u1, u2) + s * h

# Correctly apply prange within the Numba parallel context
@njit(parallel=True)
def sweep_diagonal(t, s, nx, nz, h, di, dj):
    """
    Diagonal sweeping following Detrixhe et al. (2013).
    di, dj: directions (+1 or -1)
    """
    for k in range(nx + nz - 1):
        low = max(0, k - (nz - 1))
        high = min(k, nx - 1)
        
        # Use prange for parallel execution of nodes on the same diagonal
        for m_i in prange(low, high + 1): 
            m_j = k - m_i
            
            i = m_i if di == 1 else (nx - 1 - m_i)
            j = m_j if dj == 1 else (nz - 1 - m_j)
            
            left  = t[i-1, j] if i > 0 else 1e9
            right = t[i+1, j] if i < nx-1 else 1e9
            up    = t[i, j-1] if j > 0 else 1e9
            down  = t[i, j+1] if j < nz-1 else 1e9
            
            ux = min(left, right)
            uy = min(up, down)
            
            t_new = local_solver(ux, uy, s[i, j], h)
            if t_new < t[i, j]:
                t[i, j] = t_new

def eikonal_fsm_2d(vel, source_pos, h, n_iter=2):
    """
    Main FSM Driver with diagonal sweeping methodology.
    """
    nx, nz = vel.shape # Changed from ny to nz
    slowness = 1.0 / vel 
    
    t = np.full((nx, nz), 1e9, dtype=np.float64) # Changed from ny to nz
    
    # z is the vertical axis (depth), x is the horizontal axis
    src_i_float = source_pos[0] / h # Changed source_pos[1] to source_pos[0] for x-direction
    src_j_float = source_pos[1] / h # Changed source_pos[0] to source_pos[1] for z-direction
    i0, j0 = int(round(src_i_float)), int(round(src_j_float))
    
    for i in range(max(0, i0-1), min(nx, i0+2)):
        for j in range(max(0, j0-1), min(nz, j0+2)): # Changed ny to nz
            dist = np.sqrt((i*h - source_pos[0])**2 + (j*h - source_pos[1])**2) # Changed source_pos[1] to source_pos[0] and source_pos[0] to source_pos[1]
            t[i, j] = dist * slowness[i0, j0]

    directions = [(1, 1), (-1, 1), (-1, -1), (1, -1)]

    for _ in range(n_iter):
        for di, dj in directions:
            sweep_diagonal(t, slowness, nx, nz, h, di, dj) # Changed ny to nz
            
    return t, slowness 

@njit
def calculate_slowness_gradient(slowness, h):
    """
    Calculates the slowness gradient using a more robust finite difference scheme.
    Points from high slowness to low slowness.
    """
    nx, nz = slowness.shape # Changed ny to nz
    grad_s_x = np.zeros((nx, nz), dtype=np.float64) # Changed ny to nz
    grad_s_y = np.zeros((nx, nz), dtype=np.float64) # Changed ny to nz

    # Use second-order accurate finite differences for interior points
    # and first-order for boundaries.
    for i in range(nx):
        for j in range(nz): # Changed ny to nz
            if 0 < i < nx - 1:
                grad_s_x[i, j] = (slowness[i+1, j] - slowness[i-1, j]) / (2 * h)
            elif i == 0 and nx > 1: # Forward difference at the beginning
                grad_s_x[i, j] = (slowness[i+1, j] - slowness[i, j]) / h
            elif i == nx - 1 and nx > 1: # Backward difference at the end
                grad_s_x[i, j] = (slowness[i, j] - slowness[i-1, j]) / h

            if 0 < j < nz - 1: # Changed ny to nz
                grad_s_y[i, j] = (slowness[i, j+1] - slowness[i, j-1]) / (2 * h)
            elif j == 0 and nz > 1: # Forward difference at the beginning
                grad_s_y[i, j] = (slowness[i, j+1] - slowness[i, j]) / h
            elif j == nz - 1 and nz > 1: # Backward difference at the end
                grad_s_y[i, j] = (slowness[i, j] - slowness[i, j-1]) / h
            
    return grad_s_x, grad_s_y

def load_velocity_model(filepath, Nz, Nx, h):
    """
    Loads a velocity model from a binary file (float32, Nz x Nx).
    Assumes the file contains Nx * Nz elements in row-major order,
    representing Nz rows of Nx elements each.
    Returns the model with shape (Nz, Nx) for plotting.
    """
    try:
        # Read the binary file as float32
        v_model_flat = np.fromfile(filepath, dtype=np.float32)
        
        # Check if the number of elements matches Nz * Nx
        if v_model_flat.size != Nz * Nx:
            raise ValueError(f"File size ({v_model_flat.size} elements) does not match expected dimensions (Nz={Nz}, Nx={Nx}, total={Nz*Nx} elements).")
            
        # Reshape assuming the file contains Nx columns then Nz rows (flat)
        # For (Nx, Nz) data, we want to reshape to (Nx, Nz) and then transpose to (Nz, Nx)
        # so that the first dimension corresponds to depth (z-axis) and the second to horizontal (x-axis).
        v_model = v_model_flat.reshape((Nx, Nz)).T  # Transpose to get (Nz, Nx)
        
        print(f"Loaded velocity model with shape: {v_model.shape}")
        
        return v_model

    except FileNotFoundError:
        print(f"Error: Velocity model file not found at {filepath}")
        return None
    except ValueError as ve:
        print(f"Error: {ve}")
        return None
    except Exception as e:
        print(f"An unexpected error occurred while loading the velocity model: {e}")
        return None

# --- Testing Phase ---

if __name__ == "__main__":
    # Grid parameters (nx: horizontal, nz: vertical/depth)
    NX_GRID, NZ_GRID = 681, 141  
    h = 25.0  # meters
    
    # --- Load Velocity Model from Disk ---
    # VELOCITY_MODEL_PATH = '/mnt/c/Users/Timoteo/Meu Drive/AllProjects/programacao/ModelingAlgorithms/python/marmousi_141x681_25m.bin'
    VELOCITY_MODEL_PATH = '/mnt/c/Users/Timoteo/Meu Drive/AllProjects/programacao/ModelingAlgorithms/python/vp_layered_141x681_25m.bin' 
    