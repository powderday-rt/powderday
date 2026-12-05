from __future__ import print_function
from astropy import constants
from powderday.image_processing import add_transmission_filters, convolve
from astropy import units as u
import powderday.config as cfg
import numpy as np
from hyperion.dust import SphericalDust

def make_SED(m, par, model):
    # set up the SEDs and images
    
    if cfg.par.SED_MONOCHROMATIC == True:

        # since all sources have the same spectrum just take the nu
        # from the input SED from the first source

        monochromatic_nu = m.sources[0].spectrum['nu'] * u.Hz
        monochromatic_lam = (constants.c / monochromatic_nu).to(u.micron).value[::-1]

        if cfg.par.FIX_SED_MONOCHROMATIC_WAVELENGTHS == True:
            # idx = np.round(np.linspace(np.min(np.where(monochromatic_lam > cfg.par.SED_MONOCHROMATIC_min_lam)[0]),\
            ##                           np.max(np.where(monochromatic_lam < cfg.par.SED_MONOCHROMATIC_max_lam)[0]),\
            #                           cfg.par.SED_MONOCHROMATIC_nlam))

            idx = np.where((monochromatic_lam > cfg.par.SED_MONOCHROMATIC_min_lam) & (
                        monochromatic_lam < cfg.par.SED_MONOCHROMATIC_max_lam))[0]
            _nlam = getattr(cfg.par, "SED_MONOCHROMATIC_nlam", 0)
            if _nlam and len(idx) > int(_nlam):
                idx = idx[np.round(np.linspace(0, len(idx) - 1, int(_nlam))).astype(int)]
            monochromatic_lam = np.take(monochromatic_lam, list(idx))
        m.set_monochromatic(True, wavelengths=monochromatic_lam)
        m.set_raytracing(True)
        m.set_n_photons(initial=par.n_photons_initial,
                        imaging_sources=par.n_photons_imaging,
                        imaging_dust=par.n_photons_imaging,
                        raytracing_sources=par.n_photons_raytracing_sources,
                        raytracing_dust=par.n_photons_raytracing_dust)

        m.set_n_initial_iterations(3)
        m.set_convergence(True, percentile=99., absolute=1.01, relative=1.01)
        m.set_copy_input(False)
        sed = m.add_peeled_images(sed=True, image=False)

        if cfg.par.MANUAL_ORIENTATION == True:
            sed.set_viewing_angles(np.array(cfg.par.THETA), np.array(cfg.par.PHI))

        else:
            sed.set_viewing_angles(np.linspace(0, 90, par.NTHETA).tolist() * par.NPHI,
                                   np.repeat(np.linspace(0, 90, par.NPHI), par.NPHI))
        sed.set_track_origin('basic')

        if cfg.par.SKIP_RT == False:
            m.write(model.inputfile + '.sed', overwrite=True)
            if par.n_MPI_processes > 1:
                m.run(model.outputfile + '.sed', mpi=True, n_processes=par.n_MPI_processes, overwrite=True)
            else:
                m.run(model.outputfile + '.sed', mpi=False, overwrite=True)

        print(
            '[pd_front_end]: Beginning RT Stage: Calculating SED using a monochromatic spectrum equal to the input SED')

    else:

        m.set_raytracing(True)
        m.set_n_photons(initial=par.n_photons_initial, imaging=par.n_photons_imaging,
                        raytracing_sources=par.n_photons_raytracing_sources,
                        raytracing_dust=par.n_photons_raytracing_dust)
        m.set_n_initial_iterations(7)
        m.set_convergence(True, percentile=99., absolute=1.01, relative=1.01)

        sed = m.add_peeled_images(sed=True, image=False)
        sed.set_wavelength_range(2500, 0.001, 1000.)

        if cfg.par.MANUAL_ORIENTATION == True:
            sed.set_viewing_angles(np.array(cfg.par.THETA), np.array(cfg.par.PHI))
        else:
            sed.set_viewing_angles(np.linspace(0, 90, par.NTHETA).tolist(
            ) * par.NPHI, np.repeat(np.linspace(0, 90, par.NPHI), par.NPHI))
        sed.set_track_origin('basic')

        print('[pd_front_end]: Beginning RT Stage: Calculating SED using a binned spectrum')

        # Run the Model
        if cfg.par.SKIP_RT == False:
            m.write(model.inputfile + '.sed', overwrite=True)
            if par.n_MPI_processes > 1:
                m.run(model.outputfile + '.sed', mpi=True,
                      n_processes=par.n_MPI_processes, overwrite=True)
            else:
                m.run(model.outputfile + '.sed', mpi=False, overwrite=True)



def make_DIG_SED(m, par, model):
    m.set_raytracing(True)
    m.set_n_photons(initial=par.n_photons_DIG, imaging=par.n_photons_DIG,
                    raytracing_sources=par.n_photons_DIG,
                    raytracing_dust=par.n_photons_DIG)
    m.set_n_initial_iterations(7)
    m.set_convergence(True, percentile=99., absolute=1.01, relative=1.01)

    sed = m.add_peeled_images(sed=True, image=False)
    sed.set_wavelength_range(2500, 0.001, 1000.)

    sed.set_viewing_angles(np.linspace(0, 90, 1).tolist(), np.repeat(np.linspace(0, 90, 1), 1))
    sed.set_track_origin('basic')

    print('[pd_front_end]: Beginning RT Stage: For DIG calculation')

    # Run the Model
    m.write(model.inputfile + '_DIG_energy_dumped.sed', overwrite=True)
    if par.n_MPI_processes > 1:
        m.run(model.outputfile + '_DIG_energy_dumped.sed', mpi=True, n_processes=par.n_MPI_processes, overwrite=True)
    else:
        m.run(model.outputfile + '_DIG_energy_dumped.sed', mpi=False, overwrite=True)
    
    print('[pd_front_end]: RT Stage For DIG calculation has ended')

def enable_specific_energy_spectrum(m):
    """
    Compute the specific energy absorbed in each cell as a function of
    frequency (from which the radiation field in each cell is derived), binned
    onto the frequency grid of the first dust type.

    Hyperion 1.0 and later output this as ``specific_energy_spectrum``, with
    the bins set explicitly by their edges. The edges are placed halfway (in
    log space) between the frequencies of the dust, so that the bin centres
    are the dust frequencies, as with ``compute_isrf`` in earlier development
    versions of Hyperion, which is used if available.
    """
    if hasattr(m, 'compute_isrf'):
        m.compute_isrf(True)
        return

    dust = m.dust[0]
    if not isinstance(dust, SphericalDust):
        dust = SphericalDust(dust)
    log_nu = np.log10(np.sort(np.unique(dust.optical_properties.nu)))
    log_mid = 0.5 * (log_nu[1:] + log_nu[:-1])
    log_edges = np.concatenate([[1.5 * log_nu[0] - 0.5 * log_nu[1]],
                                log_mid,
                                [1.5 * log_nu[-1] - 0.5 * log_nu[-2]]])

    m.conf.output.output_specific_energy_spectrum = 'last'
    m.set_specific_energy_spectrum_bins(10. ** log_edges)


def disable_specific_energy_spectrum(m):
    """
    Switch the frequency-resolved specific energy off again (the counterpart
    of enable_specific_energy_spectrum), so that later hyperion runs of the
    same model neither tally nor write it.
    """
    if hasattr(m, 'compute_isrf'):
        m.compute_isrf(False)
        return

    m.conf.output.output_specific_energy_spectrum = 'none'


def compute_ISRF_SED(m, par, model):
    m.set_raytracing(True)
    m.set_n_photons(initial=par.n_photons_initial, imaging=par.n_photons_imaging,
                    raytracing_sources=par.n_photons_raytracing_sources,
                    raytracing_dust=par.n_photons_raytracing_dust)
    m.set_n_initial_iterations(7)
    m.set_convergence(True, percentile=99., absolute=1.01, relative=1.01)

    sed = m.add_peeled_images(sed=True, image=False)
    sed.set_wavelength_range(2500, 0.001, 1000.)
    #sed.set_viewing_angles(np.linspace(0, 90, 1).tolist(), np.repeat(np.linspace(0, 90, 1), 1))
    sed.set_viewing_angles(np.linspace(0, 90, par.NTHETA).tolist(
            ) * par.NPHI, np.repeat(np.linspace(0, 90, par.NPHI), par.NPHI))
    sed.set_track_origin('basic')

    print('[pd_front_end]: Beginning RT Stage: For ISRF calculation')

    # hyperion writes the frequency-resolved specific energy as a single
    # HDF5 chunk, which HDF5 refuses at 4 GiB.  check the size now,
    # before the radiative transfer is run, rather than failing at the
    # very end of it.
    use_shim = _isrf_chunk_check(m, par)

    # Run the Model
    m.write(model.inputfile + '_isrf.sed', overwrite=True)
    if use_shim:
        from powderday.hyperion_shims import chunk_cap_preloaded
        with chunk_cap_preloaded():
            _run_isrf(m, par, model)
    else:
        _run_isrf(m, par, model)


def _run_isrf(m, par, model):
    if par.n_MPI_processes > 1:
        m.run(model.outputfile + '_isrf.sed', mpi=True,n_processes=par.n_MPI_processes, overwrite=True)
    else:
        m.run(model.outputfile + '_isrf.sed', mpi=False, overwrite=True)


def _isrf_array_bytes(m):
    """Size in bytes of the specific_energy_nu array hyperion will write
    for model m ([n_nu, n_dust, n_cells], 8 bytes per element), or None
    if it cannot be worked out from the model object."""
    try:
        n_dust = len(m.dust)
        dust = m.dust[0]
        if not isinstance(dust, SphericalDust):
            dust = SphericalDust(dust)
        #one frequency bin per frequency of the first dust type, for both
        #compute_isrf and specific_energy_spectrum (see
        #enable_specific_energy_spectrum)
        n_nu = len(dust.optical_properties.nu)
        n_cells = int(np.prod(m.grid.shape))                      # total cells, any hyperion grid type
        io_bytes = int(getattr(m.conf, 'physics_io_bytes', 8))   # 8 unless m.set_output_bytes(4)
        return n_nu * n_dust * n_cells * io_bytes, (n_nu, n_dust, n_cells)
    except Exception as e:
        print('[front_end_tools/compute_ISRF_SED]: could not estimate the size of specific_energy_nu (%s); '
              'skipping the HDF5 chunk-size check' % repr(e))
        return None, None


def _isrf_chunk_check(m, par):
    """Decide whether the hyperion ISRF run needs the HDF5 chunk-cap shim.

    Returns True if the shim is to be loaded.  Raises RuntimeError, before
    any radiative transfer is done, if the array is too large for a single
    HDF5 chunk and the shim is not enabled (or cannot be used)."""
    from powderday.hyperion_shims import HDF5_CHUNK_LIMIT_BYTES

    shim_on = bool(getattr(par, 'HYPERION_H5_CHUNK_SHIM', False))
    nbytes, shape = _isrf_array_bytes(m)
    if nbytes is None:
        return shim_on

    print('[front_end_tools/compute_ISRF_SED]: specific_energy_nu will be [n_nu, n_dust, n_cells] = '
          '[%d, %d, %d] = %.2f GiB (single-chunk HDF5 limit: 4 GiB)' % (shape + (nbytes / 2.**30,)))

    if nbytes < HDF5_CHUNK_LIMIT_BYTES:
        # fits in one chunk: with or without the shim the file is identical
        return shim_on

    if not shim_on:
        raise RuntimeError(
            "[front_end_tools/compute_ISRF_SED]: the frequency-resolved specific energy for this model "
            "(%.1f GiB) is larger than the 4 GiB that hyperion can write as one HDF5 chunk, so the ISRF "
            "run would fail at its very end ('HDF5 returned an error in hdf5_write_k_string').  Set "
            "HYPERION_H5_CHUNK_SHIM = True in parameters_master to have hyperion write it in several "
            "chunks (Linux only; see docs/troubleshooting.rst), or reduce the number of cells." % (nbytes / 2.**30))

    if par.n_MPI_processes > 1:
        raise RuntimeError(
            "[front_end_tools/compute_ISRF_SED]: HYPERION_H5_CHUNK_SHIM is only supported for "
            "n_MPI_processes = 1 (the shim is not forwarded through mpirun)")

    return True

    
def make_image(m_imaging, par, model,dx,dy,dz):
    print("Beginning Monochromatic Imaging RT")
    
    if cfg.par.IMAGING_TRANSMISSION_FILTER == False:
        
        # read in the filters file
        try:
            filter_data = [np.loadtxt(par.filterdir+f) for f in par.filterfiles]
        except:
            raise ValueError("Filters not found. You may be running above changeset 'f1f16eb' with an outdated parameters_master file. Please update to the most recent parameters_master format or ensure that the'filterdir' and 'filterfiles' parameters are set properly.")
            
        # Extract and flatten all wavelengths in the filter files

        wavs = []
        for single_filter in par.filterfiles:
            single_filter_data = np.loadtxt(par.filterdir+'/'+single_filter)
            wavs.append(single_filter_data[:,0])


        wavs = np.unique(np.asarray(wavs)) #remove duplicates for efficiency

        #wavs = [wav[0] for single_filter in filter_data for wav in single_filter]
        #wavs = list(set(wavs))      # Remove duplicates, if they exist

        m_imaging.set_monochromatic(True, wavelengths=wavs)
        m_imaging.set_raytracing(True)
        m_imaging.set_n_photons(initial=par.n_photons_initial,
                                imaging_sources=par.n_photons_imaging,
                                imaging_dust=par.n_photons_imaging,
                                raytracing_sources=par.n_photons_raytracing_sources,
                                raytracing_dust=par.n_photons_raytracing_dust)
    else:
        m_imaging.set_n_photons(initial=par.n_photons_initial, imaging=par.n_photons_imaging)

    m_imaging.set_n_initial_iterations(7)
    m_imaging.set_convergence(True, percentile=99., absolute=1.01, relative=1.01)

    image = m_imaging.add_peeled_images(sed=True, image=True)

    if cfg.par.IMAGING_TRANSMISSION_FILTER == True:
        add_transmission_filters(image)

    if cfg.par.MANUAL_ORIENTATION == True:
        image.set_viewing_angles(np.array(cfg.par.THETA), np.array(cfg.par.PHI))
    else:
        image.set_viewing_angles(np.linspace(0, 90, par.NTHETA).tolist()*par.NPHI, np.repeat(np.linspace(0, 90, par.NPHI), par.NPHI))

    image.set_track_origin('basic')
    image.set_image_size(cfg.par.npix_x, cfg.par.npix_y)
    image.set_image_limits(-dx/2., dx/2., -dy/2., dy/2.)

    m_imaging.write(model.inputfile+'.image', overwrite=True)
    if par.n_MPI_processes > 1:
        m_imaging.run(model.outputfile+'.image', mpi=True, n_processes=par.n_MPI_processes, overwrite=True)
    else:
        m_imaging.run(model.outputfile+'.image', mpi=False, overwrite=True)
    
    convolve(model.outputfile+'.image', par.filterfiles, filter_data)
