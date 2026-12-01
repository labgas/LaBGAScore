
import shutil
import subprocess
import os
import tempfile
import numpy as np
import scipy.io  # For matlab.engine EJ 2026-11-30
import matlab.engine
import argparse
import sys # for sys.path.insert of localizing mrtrix_io folder (EJ 2026-11-30)
sys.path.insert(0, '/data/master_github_repos/mrtrix_io')  # directory of mrtrix_io folder (EJ 2026-11-30)
# Note: mrtrix_io is stored as /path/to/folder/mrtrix_io/mrtrix_io/io/...

from mrtrix_io.io import load_mrtrix, save_mrtrix
from mrtrix_io.io.image import Image


def run_matlab_script(path_files, nb_comp, nthreads=10, Nlevels=1):
    """
    Run the MATLAB SMI estimation script and return the kernel as a numpy array.
    """
    eng = matlab.engine.start_matlab()
    eng.addpath('/data/proj_SY-NAPS/proj_SY-NAPS_WP2/code/dwi', nargout=0)  # Add the folder to the DWI2SMI MATLAB script - EJ 2026-11-20
    eng.addpath('/data/master_github_repos/SMI', nargout=0)  # Add the folder to the MATLAB path
    eng.addpath('/data/master_github_repos/CoSMoMVPA/external/NIfTI_20140122', nargout=0)  # NIfTI toolbox (load_untouch_nii) - EJ 2026-11-20

    kernel, rotinvs = eng.DWI2SMI(path_files, nb_comp, nthreads, 'Nlevels', Nlevels, nargout=2)
    eng.quit()

    # Extract and stack if present
    comps = []
    for name in ('S0', 'S2', 'S4', 'S6', 'S8'):
        if hasattr(rotinvs, name):
            comps.append(np.ascontiguousarray(getattr(rotinvs, name)))
        elif isinstance(rotinvs, dict) and name in rotinvs:
            comps.append(np.ascontiguousarray(rotinvs[name]))

    if comps:
        rotinvs_concat = np.stack(comps, axis=-1)  # shape: (X, Y, Z, ..., 3)
    else:
        print("Warning: No Rotational Invariant components found in MATLAB output.")
        rotinvs_concat = None  # or handle error

    return np.array(kernel), rotinvs_concat

def prepare_smi_dir(smi_dir):
    """
    Ensure the SMI directory is clean and ready for output.
    """
    if os.path.exists(smi_dir):
        for filename in os.listdir(smi_dir):
            file_path = os.path.join(smi_dir, filename)
            if os.path.isfile(file_path) or os.path.islink(file_path):
                os.remove(file_path)
            elif os.path.isdir(file_path):
                shutil.rmtree(file_path)
    os.makedirs(smi_dir, exist_ok=True)

def save_data_and_noise(dwi, grad=None, noise=None, smi_dir=None, mask=None):
    """
    Save DWI and noise numpy arrays as .nii files in SMI-compatible format.
    """
    import scipy.io as sio

    if smi_dir is None:
        raise ValueError("smi_dir must be provided")

    # Save gradients if provided
    if grad is not None:
        save_gradients(grad, smi_dir)

    # Save mask if provided
    if mask is not None:
        mask = np.asarray(mask)
        while mask.ndim < 3:
            mask = mask[..., np.newaxis]
        for axis in range(3):
            if mask.shape[axis] == 1:
                mask = np.repeat(mask, 2, axis=axis)
        mask_mif = os.path.join(smi_dir, 'mask_input.mif')
        save_mrtrix(mask_mif, Image(mask, grad=grad, comments='Mask'))
        mask_path = os.path.join(smi_dir, 'mask_input.nii')
        subprocess.run(f'mrconvert {mask_mif} {mask_path} -force -quiet -strides 1,2,3', shell=True)
        if mask.shape[2] == 1:
            # SMI only works with dimensions > 1 somehow
            subprocess.run(f'mrcat {mask_path} {mask_path} -axis 2 {os.path.join(smi_dir, "mask.nii")} -force -quiet', shell=True)
        else:
            subprocess.run(f'mrconvert {mask_path} {os.path.join(smi_dir, "mask.nii")} -force -quiet -strides 1,2,3', shell=True)
    # Save noise if provided
    if noise is not None:
        noise = np.asarray(noise)
        while noise.ndim < 3:
            noise = noise[..., np.newaxis]
        for axis in range(3):
            if noise.shape[axis] == 1:
                noise = np.repeat(noise, 2, axis=axis)
        noise_mif = os.path.join(smi_dir, 'noise_input.mif')
        save_mrtrix(noise_mif, Image(noise, comments='Noise data'))
        noise_path = os.path.join(smi_dir, 'noise_input.nii')
        subprocess.run(f'mrconvert {noise_mif} {noise_path} -force -quiet -strides 1,2,3', shell=True)
        if noise.shape[2] == 1:
            subprocess.run(f'mrcat {noise_path} {noise_path} -axis 2 {os.path.join(smi_dir, "noise.nii")} -force -quiet', shell=True)
        else:
            subprocess.run(f'mrconvert {noise_path} {os.path.join(smi_dir, "noise.nii")} -force -quiet -strides 1,2,3', shell=True)

    # Save DWI
    if dwi is None:
        raise ValueError("DWI data must be provided.")
        
    dwi = np.asarray(dwi)
    while dwi.ndim < 4:
        dwi = dwi[..., np.newaxis, :]
    for axis in range(3):
        if dwi.shape[axis] == 1:
            dwi = np.repeat(dwi, 2, axis=axis)
    dwi_mif = os.path.join(smi_dir, 'data.mif')
    save_mrtrix(dwi_mif, Image(dwi, grad=grad, comments='DWI data'))
    dwi_path = os.path.join(smi_dir, 'data.nii')
    subprocess.run(f'mrconvert {dwi_mif} {dwi_path} -force -quiet -strides 1,2,3,4', shell=True)
    if dwi.shape[2] == 1:
        subprocess.run(f'mrcat {dwi_path} {dwi_path} -axis 2 {os.path.join(smi_dir, "data.nii")} -force -quiet', shell=True)
    else:
        subprocess.run(f'mrconvert {dwi_path} {os.path.join(smi_dir, "data.nii")} -force -quiet -strides 1,2,3,4', shell=True)

def save_gradients(grad, smi_dir):
    """
    Save gradient tables in SMI-compatible format.
    """
    np.savetxt(os.path.join(smi_dir, 'data.bval'), grad[...,3].reshape((1, -1)))
    np.savetxt(os.path.join(smi_dir, 'data.bvec'), grad[...,:3].T)
    np.savetxt(os.path.join(smi_dir, 'data.beta'), grad[...,4].reshape((1, -1)))
    if grad.shape[-1] == 6 and len(np.unique(grad[:,5])) > 1:
        np.savetxt(os.path.join(smi_dir, 'data.TE'), grad[...,5].reshape((1, -1)))

def save_smi_params(kernel, dwi_path, smi_dir, SMI_PARAMS):
    """
    Save SMI parameter maps as .mif files.
    """
    # Convert dwi_path (.nii) to .mif for compatibility with load_mrtrix
    dwi_mif_path = os.path.splitext(dwi_path)[0] + '.mif'
    subprocess.run(f'mrconvert {dwi_path} {dwi_mif_path} -force -quiet', shell=True)
    dwi_img = load_mrtrix(dwi_mif_path)
    if dwi_img is None or dwi_img.data is None:
        raise ValueError(f"Could not load DWI image from {dwi_path}")
    sample_img = Image(dwi_img.data, vox=dwi_img.vox, comments='', transform=dwi_img.transform)
    for idx, param in enumerate(SMI_PARAMS):
        if dwi_img.data.shape[2] == 1:
            sample_img.data = kernel[..., 0, idx][..., np.newaxis]
        else:
            sample_img.data = kernel[..., idx]
        sample_img.comments = param
        sample_img.save(os.path.join(smi_dir, f'{param}.mif'))

def concat_smi_params(smi_dir, output, SMI_PARAMS, placeholder=None):
    """
    Concatenate SMI parameter maps into a single .mif file.
    """
    cat_cmd = 'mrcat ' + ' '.join([os.path.join(smi_dir, f'{param}.mif') for param in SMI_PARAMS]) + ' ' + output + ' -force -quiet'
    subprocess.run(cat_cmd, shell=True)
    if placeholder is not None:
        data = placeholder.copy()
        data.data = load_mrtrix(output).data
        data.save(output)
        subprocess.run(f'mrconvert {output} {output.replace(".mif", ".nii.gz")} -force -quiet', shell=True)
        subprocess.run(f'rm {output}', shell=True)

def load_param_maps(smi_dir, SMI_PARAMS):
    """
    Load parameter maps from .mif files and concatenate them along the last axis.
    """
    param_list = []
    for param in SMI_PARAMS:
        param_path = os.path.join(smi_dir, f'{param}.mif')
        param_img = load_mrtrix(param_path)
        if param_img is None or param_img.data is None:
            raise ValueError(f"Could not load parameter image for {param} from {param_path}")
        param_list.append(param_img.data.copy())
    params = np.stack(param_list, axis=-1)

    return params

def estimate_SMI(dwi, noise=None, grad=None, mask=None, nb_comp=3, nthreads=10,
                 lmax=8, output=None, nb_params=7, placeholder=None, Nlevels=1):
    """
    Estimate SMI parameters from DWI data.
    """
    SMI_PARAMS = ['f', 'Da', 'Depar', 'Deperp', 'fw', 'T2a', 'T2e'][:nb_params]

    tempdir = None
    created_tempdir = False
    if output is None:
        tempdir = tempfile.TemporaryDirectory()
        output = tempdir.name
        created_tempdir = True

    # Reorder shells and data to comply with SMI expectations
    ordering_result = reorder_shells_and_grad(grad)
    grad = ordering_result['grad_sorted']
    dwi = dwi[..., ordering_result['grad_indices']]

    with tempfile.TemporaryDirectory() as smi_dir:
        prepare_smi_dir(smi_dir)

        # Save all necessary data (DWI, noise, gradients, mask)
        save_data_and_noise(
            dwi=dwi,
            grad=grad,
            noise=noise,
            smi_dir=smi_dir,
            mask=mask
        )

        # Use the dwi file we saved for further processing
        dwi_file_path = os.path.join(smi_dir, 'data.nii')

        kernel, rotinvs_out = run_matlab_script(
            smi_dir, nb_comp, nthreads=nthreads, Nlevels=Nlevels
        )

        # Flatten only extra leading singleton dimensions
        input_shape = np.asarray(dwi).shape
        while hasattr(kernel, "shape") and len(kernel.shape) > 0 and kernel.shape[0] == 1 and \
              len(kernel.shape) > len(input_shape):
            kernel = kernel[0]

        # Save and load parameter maps as before
        save_smi_params(kernel, dwi_file_path, smi_dir, SMI_PARAMS)
        concat_smi_params(smi_dir, output, SMI_PARAMS, placeholder)
        # Save rotinvs in the parent directory of the output (if available)
        parent_dir = os.path.dirname(os.path.abspath(output))
        os.makedirs(parent_dir, exist_ok=True)
        if rotinvs_out is not None and placeholder is not None:
            data = placeholder.copy()
            data.data = rotinvs_out
            data.save(os.path.join(parent_dir, 'rotinvs_smi.mif'))
        param_maps = load_param_maps(smi_dir, SMI_PARAMS)

    if created_tempdir:
        tempdir.cleanup()

    return param_maps, rotinvs_out

def reorder_shells_and_grad(grad):
    """
    Reorder shells and gradient table by b-value, then beta, then TE.
    
    Parameters
    ----------
    grad : np.ndarray
        Gradient table, shape (N, 6) with columns [X, Y, Z, b, beta, TE]
    
    Returns
    -------
    dict with keys:
        'shells_orig' : np.ndarray
            Original unique shells in order of first appearance, shape (n_shells, 3)
        'shells_sorted' : np.ndarray
            Shells sorted by b -> beta -> TE, shape (n_shells, 3)
        'grad_sorted' : np.ndarray
            Gradient table reordered to match sorted shells, shape (N, 6)
        'shell_mapping' : np.ndarray
            Mapping from original shell index to sorted shell index, shape (n_shells,)
            shells_sorted[shell_mapping[i]] == shells_orig[i]
        'inverse_shell_mapping' : np.ndarray
            Inverse mapping from sorted shell index to original shell index, shape (n_shells,)
            shells_orig[inverse_shell_mapping[i]] == shells_sorted[i]
        'grad_indices' : np.ndarray
            Indices to reorder original grad to sorted grad, shape (N,)
            grad_sorted == grad[grad_indices]
        'inverse_grad_indices' : np.ndarray
            Indices to map sorted grad back to original grad, shape (N,)
            grad == grad_sorted[inverse_grad_indices]
    
    Examples
    --------
    >>> grad = np.array([[1, 0, 0, 1000, 0.5, 80],
    ...                   [0, 1, 0, 1000, 0.5, 80],
    ...                   [0, 0, 1, 2000, 1.0, 60],
    ...                   [1, 1, 0, 0, 1.0, 100]])
    >>> result = reorder_shells_and_grad(grad)
    >>> # Access sorted gradient table
    >>> grad_sorted = result['grad_sorted']
    >>> # Or equivalently: grad_sorted = grad[result['grad_indices']]
    """
    # Get original shells in order of first appearance
    _, idx_orig = np.unique(grad[:, 3:], axis=0, return_index=True)
    shells_orig = grad[:, 3:][np.sort(idx_orig)]
    
    # Sort shells by b (ascending), then beta (ascending), then TE (ascending)
    sort_indices = np.lexsort((shells_orig[:, 2],  # TE (tertiary)
                                shells_orig[:, 1],  # beta (secondary)
                                shells_orig[:, 0])) # b (primary)
    
    shells_sorted = shells_orig[sort_indices]
    
    # Create shell mapping
    shell_mapping = np.empty(len(shells_orig), dtype=int)
    shell_mapping[sort_indices] = np.arange(len(shells_orig))
    inverse_shell_mapping = sort_indices
    
    # Create mapping for gradient table rows
    # For each row in grad, find which sorted shell it belongs to
    grad_shell_indices_orig = np.zeros(len(grad), dtype=int)
    for i, row in enumerate(grad):
        shell = row[3:]
        # Find which original shell this row belongs to
        for j, orig_shell in enumerate(shells_orig):
            if np.allclose(shell, orig_shell):
                grad_shell_indices_orig[i] = j
                break
    
    # Map to sorted shell indices
    grad_shell_indices_sorted = shell_mapping[grad_shell_indices_orig]
    
    # Sort gradient table by sorted shell indices
    grad_indices = np.argsort(grad_shell_indices_sorted, kind='stable')
    grad_sorted = grad[grad_indices]
    
    # Create inverse mapping for gradient table
    inverse_grad_indices = np.empty(len(grad), dtype=int)
    inverse_grad_indices[grad_indices] = np.arange(len(grad))
    
    return {
        'shells_orig': shells_orig,
        'shells_sorted': shells_sorted,
        'grad_sorted': grad_sorted,
        'shell_mapping': shell_mapping,
        'inverse_shell_mapping': inverse_shell_mapping,
        'grad_indices': grad_indices,
        'inverse_grad_indices': inverse_grad_indices
    }


def reorder_shells(grad):
    """
    Reorder shells in a gradient table by b-value, then beta, then TE.
    
    Parameters
    ----------
    grad : np.ndarray
        Gradient table, shape (N, 6) with columns [X, Y, Z, b, beta, TE]
    
    Returns
    -------
    shells_orig : np.ndarray
        Original unique shells in order of first appearance, shape (n_shells, 3)
    shells_sorted : np.ndarray
        Shells sorted by b -> beta -> TE, shape (n_shells, 3)
    shell_mapping : np.ndarray
        Mapping from original shell index to sorted shell index, shape (n_shells,)
        i.e., shells_sorted[shell_mapping[i]] == shells_orig[i]
    inverse_mapping : np.ndarray
        Inverse mapping from sorted shell index to original shell index, shape (n_shells,)
        i.e., shells_orig[inverse_mapping[i]] == shells_sorted[i]
    
    Examples
    --------
    >>> grad = np.array([[1, 0, 0, 1000, 0.5, 80],
    ...                   [0, 1, 0, 1000, 0.5, 80],
    ...                   [0, 0, 1, 2000, 1.0, 60]])
    >>> orig, sorted_shells, mapping, inv = reorder_shells(grad)
    >>> # orig[i] is mapped to sorted_shells[mapping[i]]
    """
    result = reorder_shells_and_grad(grad)
    return (result['shells_orig'], result['shells_sorted'], 
            result['shell_mapping'], result['inverse_shell_mapping'])


def get_shells_from_grad(grad):
    """
    Extract unique shells from a gradient table.

    Parameters
    ----------
    grad : np.ndarray
        Gradient table, shape (..., 6) or (..., >=4).

    Returns
    -------
    shells : np.ndarray
        Unique shells, shape (n_shells, 3).
    """
    _, idx = np.unique(grad[:, 3:], axis=0, return_index=True)
    shells = grad[:, 3:][np.sort(idx)]
    return shells

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Estimate SMI parameters from DWI data or rotinvs.')
    parser.add_argument('--dwi', type=str, required=True, help='Path to input DWI file')
    parser.add_argument('--noise', type=str, help='Path to input noise file')
    parser.add_argument('--grad', type=str, help='Path to gradient table file')
    parser.add_argument('--nb_comp', type=int, default=3, help='Number of SMI components')
    parser.add_argument('--nthreads', type=int, default=10, help='Number of threads for MATLAB')
    parser.add_argument('--output', type=str, required=True, help='Output file')
    parser.add_argument('--nb_params', type=int, default=7, help='Number of SMI parameters to estimate')
    parser.add_argument('--mask', type=str, help='Path to mask file')
    parser.add_argument('--lmax', type=int, default=8, help='Maximum spherical harmonic order (default: 8)')
    parser.add_argument('--Nlevels', type=int, default=1, help='Number of noise levels for SMI estimation')

    args = parser.parse_args()

    dwi = load_mrtrix(args.dwi).data
    noise = load_mrtrix(args.noise).data if args.noise else None
    grad = np.loadtxt(args.grad) if args.grad else None
    if grad is not None:
        grad[grad[:, 3] == 0, 4] = 1.0  # Set beta=1 for b=0

    mask = load_mrtrix(args.mask).data if args.mask else None

    out = estimate_SMI(
        dwi=dwi,
        noise=noise,
        grad=grad,
        nb_comp=args.nb_comp,
        nthreads=args.nthreads,
        output=args.output,
        nb_params=args.nb_params,
        mask=mask,
        lmax=args.lmax,
        Nlevels=args.Nlevels,
        placeholder=load_mrtrix(args.dwi)
    )
