import numpy as np
import os,h5py,pdb
import powderday.config as cfg
from astropy import units as u
from astropy import constants as const
from powderday.pah.pah_file_read import read_draine_file
from scipy.interpolate import interp1d
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import nnls
from tqdm import tqdm

def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()


def get_Cabs(draine_directories, simulation_sizes, gsd, target_lam):
    # target_lam: The wavelength array you want Cabs to be on (e.g., pah_lam/simulation_isrf_lam)
    
    ncells = simulation_sizes.shape[0]
    n_simulation_sizes = simulation_sizes.shape[1]

    #read in files
    for file in os.listdir(draine_directories[0]):
        if file.startswith("iout_graD") and file.endswith("_0.00") and "ib" in file: Cabsfile_cation = draine_directories[0]+'/'+file
        if file.startswith("iout_graD") and file.endswith("_0.00") and "nb" in file: Cabsfile_neutral = draine_directories[0]+'/'+file
    PAH_list_cation = read_draine_file(Cabsfile_cation)    
    PAH_list_neutral = read_draine_file(Cabsfile_neutral)
 
    Cabs_cation = np.zeros([len(PAH_list_cation[0].size_list),len(PAH_list_cation[0].lam)])
    for i in range(len(PAH_list_cation)):
        Cabs_cation[i,:] = PAH_list_cation[i].cabs

    Cabs_neutral = np.zeros([len(PAH_list_neutral[0].size_list),len(PAH_list_neutral[0].lam)])
    for i in range(len(PAH_list_neutral)):
        Cabs_neutral[i,:] = PAH_list_neutral[i].cabs
        
    # Validating units for Draine files
    draine_sizes = PAH_list_cation[0].size_list*u.cm
    draine_lam = PAH_list_cation[0].lam*u.micron
    
    # Ensure target_lam has units
    if not isinstance(target_lam, u.Quantity):
        target_lam = target_lam * u.micron
        
    simulation_sizes = simulation_sizes.to(u.cm)

    # CREATE INTERPOLATION FUNCTION (Size, Lam_Draine) -> Cabs
    f_2d_interp_cation = RectBivariateSpline(draine_sizes.value, draine_lam.value, Cabs_cation, kx=3, ky=3)
    f_2d_interp_neutral = RectBivariateSpline(draine_sizes.value, draine_lam.value, Cabs_neutral, kx=3, ky=3)

    # The spline is evaluated on ascending size and wavelength grids, so
    # the regridded Cabs arrays are ordered by increasing wavelength.
    target_lam_sorted = np.sort(target_lam.value)

    # Arrays now sized to target_lam.shape[0] instead of draine_lam.shape[0]
    Cabs_cation_regrid_sizes_lam_cells = np.empty([n_simulation_sizes, target_lam.shape[0], ncells])
    Cabs_neutral_regrid_sizes_lam_cells = np.empty([n_simulation_sizes, target_lam.shape[0], ncells])
    Cabs_cation_regrid_lam_cells = np.empty([target_lam.shape[0], ncells])
    Cabs_neutral_regrid_lam_cells = np.empty([target_lam.shape[0], ncells])
    gsd_normalized = np.empty([n_simulation_sizes, ncells])

    print("[pah/isrf_decompose]: resampling Cabs from Draine files to the simulation wavelength grid")
    
    for i in tqdm(range(ncells)):
        #Evaluate interpolation at target_lam.value
        sizes_sorted = np.sort(simulation_sizes[i,:].value)
        Cabs_cation_regrid_sizes_lam_cells[:,:,i] = f_2d_interp_cation(sizes_sorted, target_lam_sorted)
        Cabs_neutral_regrid_sizes_lam_cells[:,:,i] = f_2d_interp_neutral(sizes_sorted, target_lam_sorted)
        
        # Normalize GSD
        gsd_normalized[:,i] = gsd[i,:]/np.trapz(gsd[i,:], simulation_sizes[i,:])

        # Dot product to get Cabs(lambda) for the cell
        Cabs_cation_regrid_lam_cells[:,i] = np.dot(gsd_normalized[:,i], Cabs_cation_regrid_sizes_lam_cells[:,:,i])
        Cabs_neutral_regrid_lam_cells[:,i] = np.dot(gsd_normalized[:,i], Cabs_neutral_regrid_sizes_lam_cells[:,:,i])
    
    Cabs_cation_regrid_lam_cells = (Cabs_cation_regrid_lam_cells)*u.cm**2
    Cabs_neutral_regrid_lam_cells = (Cabs_neutral_regrid_lam_cells)*u.cm**2
        
    return Cabs_cation_regrid_lam_cells, Cabs_neutral_regrid_lam_cells


def open_simulation_isrf(f):
    """
    Locate the frequency-resolved specific energy of the last iteration of
    the ISRF calculation in the hyperion output file f (opened with h5py),
    without reading the (potentially very large) array itself.

    Returns
    -------
    nu : astropy Quantity [n_nu] in Hz, the frequencies of the bins
    E_dset : h5py dataset [n_nu, n_dust, n_cells], the specific energy
        absorbed in each frequency bin, dust type and cell (erg/s/g)
    dnu : astropy Quantity [n_nu] in Hz, the widths of the bins, or None
        if the file does not record the bin edges (compute_isrf)
    dset : the h5py group of the last iteration
    """

    #this gives us the list of iterations in the initial ISRF calculation.
    iteration_list = [i for i in f.keys() if 'iteration_' in i]
    dset = f[iteration_list[-1]]

    if 'specific_energy_spectrum' in dset:
        #hyperion 1.0 and later: the bins are centred on the frequencies of
        #the first dust type (see front_end_tools.enable_specific_energy_spectrum),
        #which are read from the copy of the input in the output file, since
        #they cannot be recovered exactly from the bin edges where the
        #frequency grid of the dust is uneven
        first_dust = f['Input/Dust'][sorted(f['Input/Dust'].keys())[0]]
        nu = np.sort(np.unique(first_dust['optical_properties']['nu'][:])) * u.Hz
        E_dset = dset['specific_energy_spectrum']
        if E_dset.shape[0] != len(nu):
            raise ValueError("The number of frequency bins does not match the frequency grid of the first dust type")
        #hyperion writes the bin edges it used next to the spectrum.  energy
        #absorbed outside the outer edges is not tallied, so these are the
        #exact widths of every bin, including the end ones.
        dnu = None
        if 'specific_energy_spectrum_bin_edges' in dset:
            edges = np.array(dset['specific_energy_spectrum_bin_edges'], dtype=float).ravel()
            if len(edges) == len(nu) + 1:
                dnu = np.abs(np.diff(edges)) * u.Hz
    else:
        #development versions of hyperion before 1.0 (compute_isrf)
        nu = dset['ISRF_frequency_bins'][:] * u.Hz
        E_dset = dset['specific_energy_nu']
        dnu = None

    return nu, E_dset, dnu, dset


def read_simulation_isrf(f):
    """
    Read the frequencies and the specific energy absorbed in each frequency
    bin, dust type and cell (in erg/s/g, as an array of shape [n_nu, n_dust,
    n_cells]) from the last iteration of the ISRF calculation, given the
    output file opened with h5py.
    """

    simulation_isrf_nu, E_dset, _, _ = open_simulation_isrf(f)
    simulation_specific_energy_sum = E_dset[()]*u.erg/u.s/u.g

    return simulation_isrf_nu, simulation_specific_energy_sum


def get_isrf(gsd,reg):
    #get the wavelengths of the simulation
    f = h5py.File(cfg.model.outputfile + '_isrf.sed', 'r')

    #specific_energy_spectrum (hyperion 1.0 and later) or specific_energy_nu
    #(compute_isrf) of the last iteration of the ISRF calculation
    simulation_isrf_nu, E_dset, _, _ = open_simulation_isrf(f)
    simulation_isrf_lam = (const.c/simulation_isrf_nu).to(u.micron)

    simulation_specific_energy_sum = E_dset*u.erg/u.g/u.Hz #is [n_nu, n_dust, n_cells] big
    grid_dust_masses = reg['dust','mass'].in_units('g').to_astropy() #getting the dust masses out of yt units and into astropy units
    simulation_specific_energy_sum *= grid_dust_masses.cgs #now in erg/Hz

    #clip values that are MC noise too high
    simulation_specific_energy_sum[simulation_specific_energy_sum.value > 1.e50] = np.median(simulation_specific_energy_sum)

    ncells = grid_dust_masses.shape[0]

    # -----------------------------------------------------------------
    # DIVIDE OUT THE DUST ABSORPTION OPACITY.
    # Hyperion's specific_energy_nu is an ABSORBED quantity, per dust
    # type d:  specific_energy_nu[nu,d] = kappa_abs,d(nu) * c*u_nu*Dnu.
    # Feeding it to pah_spec as if it were the ambient field u_lambda
    # over-weights the FUV (kappa rises steeply to the UV) and biases the
    # aging trend.  We recover the ambient field by dividing each
    # dust-type slice by that type's kappa_abs(nu) BEFORE the GSD
    # convolution -- every type then yields the same u_nu, so the
    # number-weighting no longer skews the result toward small grains.
    # kappa_abs = chi*(1-albedo) is read from the SAME per-bin dust files,
    # in the SAME order, that tributary_dust_add used to build the n_dust
    # axis (via binned_dust_sizes.npz['outfile_filenames']).
    # NB: the per-bin Dnu (proportional to nu on the log ISRF grid) is
    # removed downstream in the SPA conversion, mirroring get_logU.
    # -----------------------------------------------------------------
    _dust_npz = np.load(cfg.model.PD_output_dir + '/dust_files/binned_dust_sizes.npz')
    _dust_files = _dust_npz['outfile_filenames']
    _nu_grid = simulation_isrf_nu.to(u.Hz).value
    kappa_abs = np.empty([len(_nu_grid), len(_dust_files)])
    for _d, _fn in enumerate(_dust_files):
        _fn = _fn.decode() if isinstance(_fn, bytes) else str(_fn)
        _op = h5py.File(_fn, 'r')['optical_properties'][:]
        _nn = np.asarray(_op['nu'], float)
        _order = np.argsort(_nn)
        _kabs = np.asarray(_op['chi'], float) * (1. - np.asarray(_op['albedo'], float))
        kappa_abs[:, _d] = np.interp(_nu_grid, _nn[_order], _kabs[_order])
    assert kappa_abs.shape[1] == simulation_specific_energy_sum.shape[1], \
        "[get_isrf] kappa_abs n_dust (%d) != specific_energy_nu n_dust (%d)" % (
            kappa_abs.shape[1], simulation_specific_energy_sum.shape[1])
    # floor kappa to tame MC-noise blow-up where kappa_abs -> 0 (far-IR)
    kappa_floor = np.maximum(kappa_abs, 1.e-3 * kappa_abs.max(axis=0, keepdims=True))
    specific_energy_ambient = simulation_specific_energy_sum.value / kappa_floor[:, :, None]

    #if the dust types are species-split (n_dust = nsizes*n_species,
    #flattened size-major so index = i_size*n_species+i_species), collapse
    #the species dimension before the GSD convolution.  specific_energy_
    #ambient is the ambient field times the per-type dust mass, so summing
    #over species within each size recovers field*M_total per size -- the
    #single-species quantity this size-only convolution expects.
    n_dust_ambient = specific_energy_ambient.shape[1]
    n_gsd_sizes = gsd.shape[1]
    if n_dust_ambient != n_gsd_sizes and n_dust_ambient % n_gsd_sizes == 0:
        n_sp = n_dust_ambient // n_gsd_sizes
        specific_energy_ambient = specific_energy_ambient.reshape(
            specific_energy_ambient.shape[0], n_gsd_sizes, n_sp,
            specific_energy_ambient.shape[2]).sum(axis=2)

    #convolve the simulation specific energy (ISRF) with the GSD to
    #get rid of the size dimension:
    simulation_specific_energy_gsd_convolved = np.zeros([simulation_specific_energy_sum.shape[0],simulation_specific_energy_sum.shape[2]])

    print("[isrf_decompose/get_beta_nnls]: Convolving the (kappa-divided) specific energy grid with the dust types")
    for i in tqdm(range(ncells)):
        #x = specific_energy_ambient[:,:,i]  (kappa_abs already divided out)
        simulation_specific_energy_gsd_convolved[:,i] = np.dot(specific_energy_ambient[:,:,i],gsd[i,:])
        simulation_specific_energy_gsd_convolved[:,i]/=np.sum(gsd[i,:])

    simulation_specific_energy_gsd_convolved *= u.erg/u.s #attach units back to it

    return simulation_specific_energy_gsd_convolved,simulation_isrf_nu,simulation_isrf_lam


def get_u_lambda():
    """Compute the per-cell radiation field spectral energy density u_lambda.

    The frequency-resolved specific energy that hyperion writes out
    ('specific_energy_nu') is the absorbed power per unit dust mass summed
    within each frequency bin, i.e. for dust type d and bin b:

        E_bin(b, d, cell) ~= 4 pi J_nu kappa_abs,nu(d) dnu_b    [erg/s/g]

    It is *not* an energy density: it carries the absorption opacity
    weighting, the bin width, and is a rate.  Because hyperion's
    path-length estimator deposits tmin * kappa_d * energy for *every*
    dust type present in a cell, E_bin(d)/kappa_d is identical for all
    dust types present, so we can invert to the mean intensity via

        4 pi J_nu dnu_b = sum_d E_bin(d) / sum_{d present} kappa_abs,nu(d)

    and the energy density follows from u_nu = 4 pi J_nu / c and
    u_lambda = u_nu c / lambda^2:

        u_lambda = 4 pi J_nu / lambda^2    [erg/cm^4]

    Note this is a complete inversion: unlike get_isrf it involves no
    dust masses, no cell volumes, and divides by the actual per-bin
    widths dnu (so it does not assume a log-uniform frequency grid).

    Returns
    -------
    u_lambda : astropy Quantity [n_cells, n_nu] in erg/cm^4
    nu : astropy Quantity [n_nu] in Hz (same ordering as the ISRF file)
    lam : astropy Quantity [n_nu] in micron
    """

    f = h5py.File(cfg.model.outputfile + '_isrf.sed', 'r')
    #specific_energy_spectrum (hyperion 1.0 and later) or specific_energy_nu
    #(compute_isrf); E_dset is the dataset on disk, not yet read
    nu, E_dset, dnu_file, dset = open_simulation_isrf(f)
    lam = (const.c / nu).to(u.micron)

    #the frequency-resolved array E_bin is [n_nu, n_dust, n_cells] on
    #disk.  everything below needs only two reductions of it:
    #
    #   E_sum   [n_nu, n_cells]   = E_bin summed over the dust types
    #   present [n_dust, n_cells] = dust type has any deposit in the cell
    #
    #so rather than holding all of E_bin in memory (tens of GiB for
    #models with ~1e6 cells) it is read in blocks of whole frequency
    #slices and reduced block by block.  the blocks follow the chunks
    #the dataset was written in, so every chunk is decompressed exactly
    #once: hyperion writes a single chunk for arrays under 4 GiB (one
    #block = the whole array, i.e. the same single read as before), and
    #with HYPERION_H5_CHUNK_SHIM the chunks are groups of complete
    #frequency slices.  the operations and their order are the same as
    #for the whole array, so the result is identical.
    n_nu, n_dust, n_cells = E_dset.shape
    block = E_dset.chunks[0] if E_dset.chunks is not None else n_nu

    #sanity bound for the frequency-resolved array against corrupted
    #elements: physically, no single frequency bin can carry more
    #absorbed power than the bolometric (scalar) specific energy of the
    #same dust type and cell, since the scalar is the sum over bins.
    #isolated elements violating this bound by many orders of magnitude
    #have been traced to uninitialized-memory values in the file and
    #would otherwise propagate into unphysically luminous PAH point
    #sources.
    scalar = np.array(dset['specific_energy'])
    try:
        bound = scalar.reshape((n_dust, n_cells))[None, ...] * (1. + 1.e-3)
    except ValueError:
        bound = None
        print("[pah/isrf_decompose]: WARNING: could not apply the "
              "bolometric sanity bound (unexpected specific_energy shape)")

    E_sum = np.zeros((n_nu, n_cells))            #[n_nu, n_cells], erg/s/g
    present = np.zeros((n_dust, n_cells), dtype=bool)
    n_bad = 0
    for i0 in range(0, n_nu, block):
        i1 = min(i0 + block, n_nu)
        E_blk = E_dset[i0:i1]                    #[<=block, n_dust, n_cells]
        E_blk[~np.isfinite(E_blk)] = 0.
        if bound is not None:
            bad = E_blk > bound
            n_bad += int(bad.sum())
            E_blk[bad] = 0.
            del bad
        #dust types with zero density in a cell never accumulate
        #specific energy, so they must be left out of the opacity sum
        #for that cell
        present |= np.any(E_blk > 0, axis=0)
        E_sum[i0:i1] = np.sum(E_blk, axis=1)
        del E_blk
    f.close()
    del scalar, bound
    if n_bad:
        print("[pah/isrf_decompose]: WARNING: zeroing %d "
              "specific_energy_nu elements that exceed the bolometric "
              "bound (corrupt frequency-resolved data)" % n_bad)

    #read the absorption opacity of each dust type from the same dust
    #files that were handed to hyperion.  the ISRF frequency bins are
    #the first dust file's frequency grid, so for matching grids the
    #log-log interpolation below is exact.
    dust_data = np.load(cfg.model.PD_output_dir + '/dust_files/binned_dust_sizes.npz')
    dust_filenames = dust_data['outfile_filenames']

    if len(dust_filenames) != n_dust:
        raise ValueError("[pah/isrf_decompose]: number of dust files (%d) does not match the "
                         "dust dimension of specific_energy_nu (%d)" % (len(dust_filenames), n_dust))

    kappa_abs = np.zeros([n_dust, len(nu)])
    for idust in range(n_dust):
        fn = dust_filenames[idust]
        fn = fn.decode() if isinstance(fn, bytes) else str(fn)
        df = h5py.File(fn, 'r')
        topt = df['optical_properties']
        dust_nu = np.array(topt['nu'])
        dust_kappa = np.array(topt['chi']) * (1. - np.array(topt['albedo']))
        df.close()
        order = np.argsort(dust_nu)
        kappa_abs[idust, :] = 10.**np.interp(np.log10(nu.value),
                                             np.log10(dust_nu[order]),
                                             np.log10(dust_kappa[order]))

    kappa_eff = np.dot(kappa_abs.T, present)     #[n_nu, n_cells], cm^2/g

    #floor the opacity at a small fraction of each cell's own spectral
    #peak before inverting.  in cells whose present dust types have a
    #negligible opacity at some frequencies (e.g. only very small grains,
    #which are nearly transparent in the far-infrared), the deposited
    #energy there is Monte Carlo noise, and dividing it by a vanishing
    #opacity would amplify that noise into unphysically large radiation
    #fields (and, downstream, PAH point-source luminosities).  the same
    #protection, with the same threshold, is used on the per-type
    #opacities in get_isrf.
    kappa_eff = np.maximum(kappa_eff,
                           1.e-3 * kappa_eff.max(axis=0, keepdims=True))

    fourpi_Jnu_dnu = np.zeros(E_sum.shape)
    w = kappa_eff > 0
    fourpi_Jnu_dnu[w] = E_sum[w] / kappa_eff[w]
    fourpi_Jnu_dnu = fourpi_Jnu_dnu * u.erg / u.s / u.cm**2

    if dnu_file is not None:
        #hyperion 1.0 and later: the widths of the bins that hyperion
        #actually used, from the bin edges recorded in the output file
        dnu = dnu_file
    else:
        #compute_isrf: bin widths (midpoint to midpoint).  the end bins are
        #half-open in hyperion and collect all out-of-range flux, so their
        #width is a one-sided approximation there.
        dnu = np.abs(np.gradient(nu.value)) * u.Hz

    u_lambda = (fourpi_Jnu_dnu.T / dnu / lam.to(u.cm)**2).to(u.erg / u.cm**4)

    return u_lambda, nu, lam


def get_beta_nnls(draine_directories, gsd, simulation_sizes, reg):

    simulation_specific_energy_gsd_convolved,simulation_isrf_nu,simulation_isrf_lam = get_isrf(gsd,reg)
    
    #we have read in the draine directories explicitly to ensure that the ordering of them is identical from pah_source_create
    isrf_files = []
    for directory in draine_directories:
        for file in os.listdir(directory):
            if file.startswith("isrf"):
                isrf_files.append(file)


    '''#note - this bit isn't formally needed, and even still, it reads
    in 2x iout files (compared to the isrf files) since there's a Cabs for
    the cation state of PAHs, and one for the neutral


    iout_U0_files = [] #just saving the U=0 files since we just need them to grab C_abs
    for directory in draine_directories:
    for file in os.listdir(directory):
        if file.startswith("iout_graD") and file.endswith("_0.00"):
            print(directory,file)
            iout_U0_files.append(file)
    
    '''
        

    #get the length of a basis ISRF vector
    data = np.loadtxt(draine_directories[0]+'/'+isrf_files[0],skiprows=7,usecols=(0,1))
    nlam = len(data[:,0])
    draine_lam = data[:,0]*u.micron
    basis_isrf_vectors = np.zeros([len(draine_directories),nlam])
 


    for counter, (directory,file) in enumerate(zip(draine_directories,isrf_files)):
        data = np.loadtxt(directory+'/'+file,skiprows=7,usecols=(0,1))
        basis_isrf_vectors[counter] = data[:,1]
        
    #add the units (as listed in the files)
    basis_isrf_vectors *= u.erg/u.cm**3

    #the draine vectors are in erg/cm**3 density.  we employ u_nu
    #(erg/cm^3) * c/4pi = I_nu (erg/s/cm*2/Hz) to get I_nu.  then we
    #multiply by an
    #arbitrary constant (1) to get rid of the cm^2.  the reason we can do
    #that is taht we only want the *relative* contributions of the basis
    #vectors to the local ISRF.  the normalization will get set later by
    #the grain size distribution anyways.

    basis_isrf_vectors *= const.c/(4.*np.pi)  #erg/s/cm**2
    basis_isrf_vectors = basis_isrf_vectors.to(u.erg/u.s/u.cm**2)
    basis_isrf_vectors *= 1*u.cm**2 #erg/s
    

    #4 now resample the hyperion ISRF to the wavelengths of the Draine
    #basis ISRFs so that we can NNLS
    f_1d_interp_lam = interp1d(simulation_isrf_lam.to(u.micron).value,simulation_specific_energy_gsd_convolved.cgs.T.value,kind='cubic')
    simulation_specific_energy_sum_regrid = f_1d_interp_lam(draine_lam.to(u.micron).value).T

    #the regridding can turn some wavelengths where there was 0 emission
    #(from too low photon count simulations) to negative, so we zero these
    #back out.
    simulation_specific_energy_sum_regrid[simulation_specific_energy_sum_regrid < 0] = 0

    #in the interpolation we lost our units, so lets get them back
    simulation_specific_energy_sum_regrid *= u.erg/u.s


    
    #redefining this here -- the original definition is in get_isrf() though this is functionally equivalent
    ncells = reg['dust','mass'].in_units('g').to_astropy().shape[0]
    simulation_sizes = np.broadcast_to(simulation_sizes,(ncells,simulation_sizes.shape[0]))*u.micron
    gsd = gsd.value

    Cabs_cation_regrid,Cabs_neutral_regrid = get_Cabs(draine_directories,simulation_sizes,gsd,simulation_isrf_lam)
     
    if cfg.par.SKIP_LOGU_CALC == False:
        #logU_grid = get_logU(simulation_specific_energy_sum_regrid,Cabs_cation_regrid,Cabs_neutral_regrid,draine_lam,simulation_isrf_lam,reg)
        logU_grid = get_logU(simulation_specific_energy_gsd_convolved, 
                             Cabs_cation_regrid, 
                             Cabs_neutral_regrid, 
                             simulation_isrf_lam, 
                             reg)
    else:
        print("[pah/isrf_decompose:] SKIP_LOGU_CALC is set to True: Assuming logU across the grid is 0")
        logU_grid = np.zeros(ncells)








    #5. then nnls!  with nnls, we can then sum the PAH components for each
    #cell accordingly.  note - because the ISRF computed from hyperion has
    #the infrared component saved, we need to cut off our ISRF for both
    #the hyperion model and draine basis functions at some wavelength
    #before thermal IR emission gets big, like maybe 10 micron.  also may
    #be useful to renormalize things so that we don't have 10s of orders
    #of mag difference bewteen the ISRF field and basis vectors.
    
    beta_nnls = np.zeros([basis_isrf_vectors.shape[0],simulation_specific_energy_sum_regrid.shape[1]])
    ncells = simulation_specific_energy_sum_regrid.shape[1]

    np.savez(cfg.model.PD_output_dir+'isrf.npz',lam = draine_lam.to(u.micron).value,isrf = np.sum(simulation_specific_energy_sum_regrid,axis=1).value,basis_isrf_vectors=basis_isrf_vectors.value)
    
    x = basis_isrf_vectors
    y = simulation_specific_energy_sum_regrid

    #cut off everything after 1 micron
    idx = (np.abs(draine_lam.to(u.micron).value - 1)).argmin()
    x = x[:,0:idx]
    y = y[0:idx,:]
    


    
    for i in tqdm(range(ncells)):
        #cells whose regridded radiation field carries non-finite
        #values cannot be decomposed; leave their coefficients at zero
        #(the NNLS decomposition is diagnostic under the SPA engine).
        if not np.all(np.isfinite(y[:,i])):
            beta_nnls[:,i] = 0.
            continue
        beta_nnls[:,i] = nnls(x.T,y[:,i])[0]
        isrf_lum = np.trapz(simulation_specific_energy_sum_regrid[:,i]/draine_lam,draine_lam)
        nnls_lum = np.trapz(np.dot(x.T,beta_nnls[:,i])/draine_lam[0:idx],draine_lam[0:idx])
        if nnls_lum.value == 0 or not np.isfinite(nnls_lum.value):
            continue
        beta_nnls[:,i]*=isrf_lum.value/nnls_lum.value
    

    return beta_nnls,logU_grid


def get_logU(cell_isrf, Cabs_cation, Cabs_neutral, lam, reg):
    
    cell_sizes = reg.parameters['cell_size'].value * u.cm

    #Convert ISRF (erg/s) -> Energy Density (erg/cm^3)
    cell_isrf = (cell_isrf / (cell_sizes**2.))
    cell_isrf /= (const.c * 4 * np.pi)
    cell_isrf = cell_isrf.to(u.erg / u.cm**3)
    
    nu = (const.c / lam).to(u.Hz)

    # The input cell_isrf acts as u_nu * nu (or similar), so we must divide by nu 
    # to get the correct spectral density units (erg/cm^3/Hz) for the integral.
    # We transpose to broadcast (n_cells, n_freq) / (n_freq) -> then transpose back.
    cell_isrf = (cell_isrf.T / nu).T

    h_ref = 1.958e-12 * u.erg / u.s 
    
    y = cell_isrf * const.c * Cabs_neutral / h_ref
    
    U = np.abs(np.trapz(y, nu, axis=0)).decompose()

    U[U <= 0] = 1.e-10
    U[U >= 1e4] = 1.e4
    
    logU = np.log10(U)

    return logU
