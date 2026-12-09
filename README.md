# dwigradunwarp
![ Status ](https://img.shields.io/badge/Status-In%20development-orange)
![ Code execution ](https://img.shields.io/badge/Code%20executability-Not%20ready-red)

`dwigradunwarp` is a Python toolbox for correcting the gradient nonlinearity effects in diffusion-weighted MRI (DWI) data. Currently, it can
process Siemens data. Development input for other vendors is welcome!  

This toolbox is based on the `gradunwarp` package - [Human Connectome Project version of the gradunwarp package](https://github.com/Washington-University/gradunwarp).
All original development credit belongs to the `gradunwarp` developers.

> [!IMPORTANT]  
> I have most of the code ready, I just need to organize it into the repo. **ETA Dec 2026 / Jan 2027**


## Additions in `dwigradunwarp`
### Major
- automatic spatial unwarping of the 4D DWI data.
- automatic calculation of the voxelwise gradient vectors and b-values (i.e. voxelwise B-matrix).
- allows for pre-evaluation of the spherical harmonic coefficients (centers can run once and distribute the pre-evaluated .npz files). This allows for significantly faster processing times.
- optional quality assessment output for both the spatial unwarping and the voxelwise B-matrix.
- compatible with *.nii, *.nii.gz, *.mgh, *.mgz, *.mif
### Minor
- removed all dependencies on Python 2.* and only Python 3.* is now compatible. 
 

## Exposed commands
`dwigradunwarp` - full utility. Runs spatial unwarping and voxelwise B-matrix calculation on the 4D DWI input data.  
`gradient_unwarp` - spatial unwarping tool, functionally very similar to the original `gradient_unwarp.py`  
`voxelwise_bmatrix` - estimates only the voxelwise B-matrix given the 4D DWI data and .coeff file (or pre-evaluated .npz file)  
`evaluate_spharms` - evaluates the spherical harmonic coefficients from the .coeff file and stores them as .npz. Allows for immediate reuse on data from the same hardware.    



## Installation
TODO  


## Usage
Generally, the most common usage follows the full utility command
```bash
dwigradunwarp --i <dwi.nii> --coeff <grad.coeff> --out </path/to/output_prefix>
```


## Required inputs
You either need the `*.coeff` / `*.grad` file containing the coil-specific spherical harmonic coefficients;
or a set of pre-evaluated coefficients in the .npz format.

## Acknowledgement of dependencies
- [gradunwarp](https://github.com/Washington-University/gradunwarp) - forms the foundation for the gradient nonlinearity correction
- [mrtrix3-pyio](https://github.com/dchristiaens/mrtrix3-pyio) - allows for .mif compatibility
- [compute_spatial_btable.py](https://gist.github.com/tetsuyacht/6a4b59d9daccb4f62efa77f29be3c1f0/revisions) - the voxelwise B-matrix estimation follows the code by `tetsuyacht` and `mpaquette`


## Original gradunwarp credit
### HCP
* Jon Polimeni - gradunwarp follows his original MATLAB code
* Karl Helmer - Project Incharge
* Krish Subramaniam
* Nibabel team


## References
TODO