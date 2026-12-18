"""Phase 1 recovery of two stellar disks on a fixed synthetic KCWI field.

Run from the CRD_DAP root in the crd_dap environment. For example:

    python tests/04_validity/Validate_Script4_Recovery.py --experiment 1 --workers 14

Use --experiment all to process the six cases in order. Add --resume to keep
completed bins and completed disk solutions. An interrupted global fit restarts
from the same seed. Use a new --output-dir for a different smoothing strength.

Each case runs A (known V and dispersion), B (known V) and C (Stages 3 to 6).
The spectra contain no random noise. Only the fit weights use S/N = 50.
"""
from __future__ import annotations

import argparse
from contextlib import closing
import json
import logging
import multiprocessing as mp
import os
from pathlib import Path
import sqlite3
import sys
import time
from importlib.metadata import version

# Keep a worker from starting a second pool of BLAS threads.
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from crd_utils import global_disk, populations, runtime, script07_fits as fits, templates
from crd_utils.global_disk_io import file_hash, load_json, save_json
from crd_utils.script07_products import aperture_statistics

DEFAULT_XSL = Path.home() / 'Desktop/CRD_Decomposition/CRD_DAP_TestData/spectra_xsl_9.0.npz'
OPTIMIZER = dict(seed=20261024, population_factor=6, global_iterations=80, local_starts=4,
                 local_iterations=400, tolerance=1e-5, powell_max_restarts=100,
                 powell_stability_window=4, powell_node_tol_kms=3., powell_los_tol_kms=.25)


START = np.array([0.2, -0.2, 5., 65., 15.])
NODE_STEP = 0.7
SPEEDS = np.array([200., 175.])
TURNOVER = np.array([2., 2.5])
# for 50km/s spacing
#GRID = dict(va_grid=np.linspace(-400, 400, 17), vb_grid=np.linspace(-400, 400, 17),
#            fa_grid=np.arange(1, 10) / 10, sigma_start_a=50., sigma_start_b=50.)
# for 20km/s spacing
GRID = dict(va_grid=np.linspace(-400, 400, 41), vb_grid=np.linspace(-400, 400, 41),
            fa_grid=np.arange(1, 10) / 10, sigma_start_a=50., sigma_start_b=50.)


def rotation(radius):
    """Input circular speeds. This function never supplies an optimizer start."""
    return (2 / np.pi) * SPEEDS * np.arctan(np.asarray(radius)[..., None] / TURNOVER)


def field():
    """One point per aperture. The major axis runs north at PA zero."""
    x, y = np.meshgrid((np.arange(10) - 4.5) * 8.4 / 10, (np.arange(24) - 11.5) * 20.4 / 24)
    inc = np.deg2rad(70.)
    radius = np.hypot(y, x / np.cos(inc)).ravel()
    projection = np.sin(inc) * y.ravel() / radius
    velocity = projection[:, None] * rotation(radius) * [1., -1.]
    return x, y, radius, projection, velocity


def disk_problem(cubes):
    """Freeze full field nodes at the perturbed reference geometry, as in Stage 4."""
    x, y, *_ = field()
    r0, _ = global_disk.disk_coordinates(x - START[0], y - START[1], *START[2:4])
    nodes = global_disk.radial_nodes(NODE_STEP, NODE_STEP, r0.max(), outward=True)
    bounds = np.vstack((START[:, None] + np.array([1., 1., 20., 15., 100.])[:, None] * [-1., 1.],
                        np.tile([0., 400.], (2 * len(nodes), 1))))
    ids = np.arange(x.size)
    iy, ix = np.unravel_index(ids, x.shape)
    # A single member and no PSF make the spatial weights cancel exactly.
    return global_disk.DiskProblem(
        east=x, north=y, light=np.ones_like(x), member_y=iy, member_x=ix,
        member_bin=ids, selected=ids, bin_ids=ids, chi2=cubes,
        va_axis=GRID['va_grid'], vb_axis=GRID['vb_grid'], fractions=GRID['fa_grid'],
        nodes=nodes, bounds=bounds, initial_geometry=START.copy(), initial_speed=150.,
        sign_a=1, kernel=None)


def node_support(nodes, radius, projection):
    """Only geometric sensitivity. Many samples can still carry little leverage."""
    basis = np.eye(len(nodes) + 1)[:, 1:]
    design = projection[:, None] * np.column_stack(
        [np.interp(radius, np.r_[0., nodes], col) for col in basis.T])
    support = np.count_nonzero(design, axis=0)
    rank = int(np.linalg.matrix_rank(design))
    return design, dict(nodes_arcsec=nodes.tolist(), rank=rank, rank_deficit=len(nodes)-rank,
                        support=support.tolist(), unsupported_arcsec=nodes[support == 0].tolist(),
                        column_norms=np.linalg.norm(design, axis=0).tolist())


def interpolation_check(problem):
    """Evaluate the model at the exact geometry without fitting or scoring a spectrum."""
    _, _, radius, projection, velocity = field()
    nodes = problem.nodes
    reference = np.r_[0., 0., 0., 70., 0., rotation(nodes).T.ravel()]
    model = np.column_stack(problem.predict(reference)[:2])
    design, diagnostics = node_support(nodes, radius, projection)
    np.testing.assert_allclose(model, (design @ rotation(nodes)) * [1., -1.], atol=1e-10)
    diagnostics['max_error_kms'] = np.max(np.abs(model - velocity), axis=0).tolist()
    return model, diagnostics



CASES = {
    1: ((10., 0.), (10., 0.), .5),
    2: ((10**.6, 0.), (10., 0.), .5),
    3: ((10., 0.), (10**.6, 0.), .5),
    4: ((10., 0.), (10., -.6), .5),
    5: ((10**.6, 0.), (10., -.6), .5),
    6: ((10**.6, 0.), (10., -.6), .8),
}
ARMS = {'BL': ((3700., 5350.), (4800., 5300.), 3600., 30.),
        'RH3': ((8470., 8900.), (8470., 8900.), 10000., 10.)}


def library(path):
    bases = {}
    for arm, (fit, reference, resolving_power, dv) in ARMS.items():
        bases[arm] = templates.prepare_xsl_rh3_templates(
            xsl_path=path, fit_range=fit, velscale=dv, template_medium='air',
            target_fwhm_rest=lambda w: w / resolving_power,
            velocity_padding_kms=2400., normalization_range=reference)
    return bases


def population_ids(meta, case):
    """Reject missing SSPs instead of silently changing the injected galaxy."""
    indices = []
    for age, metal in CASES[case][:2]:
        i, = np.flatnonzero(np.isclose(meta['ages'], age))
        j, = np.flatnonzero(np.isclose(meta['metals'], metal))
        indices.append(i * len(meta['metals']) + j)
    return indices


def synthesize(bases, indices, case):
    """Preserve BL normalization across arms. Keep the two contributions separate."""
    _, _, radius, _, velocity = field()
    frac = CASES[case][2]
    formed = np.array([frac, 1. - frac]) / bases['BL'].normalization[indices]
    spectra = {}
    for arm, basis in bases.items():
        fit, _, _, dv = ARMS[arm]
        use = (basis.wavelength >= fit[0]) & (basis.wavelength <= fit[1])
        light = np.exp(-radius[:, None] / 5.) * (formed * basis.normalization[indices])
        total = light.sum(axis=1)
        # Convolve padded SSPs independently of pPXF. A Gaussian in log wavelength
        # with a phase shift imposes the LOSVD before we select the fitted pixels.
        omega = 2 * np.pi * np.fft.rfftfreq(len(use), d=dv)
        components = []
        for d, index in enumerate(indices):
            transform = np.fft.rfft(basis.templates[:, index])
            kernel = np.exp(-.5 * (60. * omega)**2 - 1j * velocity[:, d, None] * omega)
            flux = np.fft.irfft(transform * kernel, n=len(use), axis=1)[:, use]
            components.append(flux * light[:, d, None])
        model = (components[0] + components[1]) / total[:, None]
        if not np.isfinite(model).all() or np.any(light <= 0):
            raise ValueError(f'Invalid input spectrum for case {case} in {arm}')
        spectra[arm] = dict(model=model, noise=np.full_like(model, .02),
                            good=np.ones_like(model, dtype=bool), light=light, scale=total,
                            components=components, use=use)
    return spectra


def fit_setups(path, bases, meta):
    setups = {}
    for arm, basis in bases.items():
        (lo, hi), _, _, dv = ARMS[arm]
        lam = basis.wavelength
        wave = lam[(lam >= lo) & (lam <= hi)]
        n = basis.templates.shape[1]
        if n != len(meta['ages']) * len(meta['metals']):
            raise ValueError(f'{path}: template and SSP grids disagree')
        matrix = np.column_stack((basis.templates, basis.templates))
        common = dict(wavelength=wave, template_wavelength=lam, velscale=dv,
                      component=np.repeat([0, 1], n), fraction_tolerance=1e-5)
        if arm == 'RH3':
            setups[arm] = dict(**common, templates=matrix, degree=4, mdegree=0, regul=0.,
                               sigma_bounds=(5., 250.), sigma_warning=2., baseline=50.)
        else:
            setups[arm] = dict(**common, matrix=matrix, mdegree=8, n_stellar=n,
                               vsyst=templates.C_KMS * np.log(lam[0] / wave[0]),
                               stellar_normalization=basis.normalization, population_metadata=meta,
                               gas_names=[], gas_seed=[], gas_by_bin=np.zeros((240, 0), bool))
    return setups


def initialize(setups, spectra):
    global WORKER_SETUP
    WORKER_SETUP = setups
    fits.initialize_worker(setups, spectra, GRID)


def evaluate_bin(task):
    """Use Stage 7's compact records, with all 99 states and no perturbation."""
    stage, bid, kin = task
    if stage == 'C03':
        _, cube, audit = fits.grid_worker((bid, 0, 0))
        return bid, audit, np.asarray(cube, dtype='<f8').tobytes()

    arm = 'RH3' if stage.endswith('05') else 'BL'
    setup = WORKER_SETUP[arm]
    spectrum = fits.mock_spectrum(arm, bid, 0, 0)
    profile = fits.empty_profile(arm, bid, kin)
    start = [50., 50.] if arm == 'RH3' else []
    for index in range(len(fits.FRACTIONS)):
        fits._fit(profile, index, start, setup, spectrum)
    audit = fits.audit_profile(profile)
    winner = profile['winner']
    audit.update(winner=winner, scores=profile['scores'])
    return bid, audit, None


def encode(value):
    if isinstance(value, np.ndarray):
        return encode(value.tolist())
    if isinstance(value, np.generic):
        return encode(value.item())
    if isinstance(value, (tuple, list)):
        return [encode(i) for i in value]
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def scan(pool, db, case, stage, tasks, workers):
    """Commit each completed bin in the parent, including unsuccessful fits."""
    records = {}
    for bid, audit, blob in db.execute(
            'SELECT bid, audit, cube FROM bins WHERE stage=?', (stage,)):
        records[bid] = (json.loads(audit), blob)
    if not records.keys() <= tasks.keys():
        raise RuntimeError(f'Inconsistent checkpoints for {stage}')
    todo = [(stage, bid, kin) for bid, kin in tasks.items() if bid not in records]
    label = f'Case {case}/6 | {stage[0]} | Stage {stage[1:]}'
    print(f'{label} | {len(records)}/{len(tasks)} bins saved', flush=True)
    progress = runtime.BinProgress(len(tasks), len(records), workers, label=label)
    try:
        pending = pool.imap_unordered(evaluate_bin, todo, chunksize=1)
        while len(records) < len(tasks):
            progress.refresh()
            try:
                bid, audit, blob = pending.next(timeout=2.)
            except mp.TimeoutError:
                continue
            audit = encode(audit)
            with db:
                db.execute('INSERT INTO bins VALUES (?, ?, ?, ?)',
                           (stage, bid, json.dumps(audit, allow_nan=False), blob))
            records[bid] = (audit, blob)
            progress.checkpoint(audit['elapsed_seconds'])
            if not progress.enabled and len(records) % 10 == 0:
                print(f'{label} | {len(records)}/{len(tasks)} bins saved', flush=True)
            if stage == 'C03' and audit['minimum'] is None:
                raise RuntimeError(f'No usable grid in aperture {bid}. Inspect the C03 audit.')
    finally:
        progress.clear()
    print(f'{label} | {len(records)} complete', flush=True)
    return records


def recover_disk(records, out, coefficient):
    failed = [i for i, (audit, _) in records.items() if audit['minimum'] is None]
    if failed:
        raise RuntimeError(f'Cannot fit the full field. No usable grid in {failed}')
    path = out / 'disk_fit.json'
    if path.exists():
        return load_json(path)
    # read from earlier what the grid is and determine the shape of it
    shape = (len(GRID['va_grid']), len(GRID['vb_grid']), len(GRID['fa_grid']))
    cubes = np.stack([np.frombuffer(records[i][1], dtype='<f8').reshape(shape)
                      for i in range(len(records))])
    print(f'{out.name} | C | Stage 04 | fitting both disks', flush=True)
    result = global_disk.fit_disk(disk_problem(cubes), coefficient, **OPTIMIZER)
    save_json(path, result)
    return result


def recover(pool, db, case, out, args):
    """Keep truth out of C. Run the cheaper controls before the full grid."""
    velocity = field()[-1]
    methods = {}
    for branch in 'ABC':
        if branch == 'C':
            grid = scan(pool, db, case, 'C03', dict.fromkeys(range(240)), args.workers)
            fit = recover_disk(grid, out, args.coefficient)
            velocity = np.column_stack((fit['va'], fit['vb']))
        red = {}
        sigma = np.full_like(velocity, 60.)
        if branch != 'A':
            red = scan(pool, db, case, branch + '05', dict(enumerate(velocity)), args.workers)
            for i, (audit, _) in red.items():
                sigma[i] = audit['winner']['sigma'] if audit['winner'] else np.nan
        kin = {i: [va, sa, vb, sb] for i, ((va, vb), (sa, sb)) in enumerate(zip(velocity, sigma))
               if np.isfinite([va, vb, sa, sb]).all()}
        blue = scan(pool, db, case, branch + '06', kin, args.workers)
        methods[branch] = (velocity, sigma, red, blue)
    return methods, fit


def errors(values):
    finite = values[np.isfinite(values)]
    if not len(finite):
        return dict(count=0)
    return dict(count=len(finite), mean=np.mean(finite), rms=np.sqrt(np.mean(finite**2)),
                median_abs=np.median(abs(finite)), max_abs=np.max(abs(finite)))


def differences(left, right):
    return {k: left[k] - right[k] for k in left.keys() & right.keys()}


def report(case, out, methods, disk, spectra, setup, indices):
    """Compare like apertures. Retain usable red measurements even if blue fails."""
    from astropy.table import Table

    x, y, radius, _, velocity = field()
    reference, geometry = interpolation_check(disk_problem(None))
    light = spectra['BL']['light']
    truth_weights = np.zeros((len(radius), 2, setup['n_stellar']))
    truth_weights[:, [0, 1], indices] = light
    true_aperture, _, _ = aperture_statistics(truth_weights, setup)
    truth = dict(VA=velocity[:, 0], VB=velocity[:, 1],
                 SIGMA_A=np.full(len(radius), 60.), SIGMA_B=np.full(len(radius), 60.))
    for arm, data in spectra.items():
        truth['FA_' + arm] = data['light'][:, 0] / data['scale']
    for d in 'AB':
        for stat in fits.BL_STATS:
            key = f'{d}_{stat}'
            truth[key] = np.full(len(radius), true_aperture[key])
    rows = []
    weights = {}
    measures = {}
    summaries = {}
    for branch, (v, sigma, red, blue) in methods.items():
        restored = np.full_like(truth_weights, np.nan)
        result = dict(VA=v[:, 0], VB=v[:, 1], SIGMA_A=sigma[:, 0], SIGMA_B=sigma[:, 1])
        for key in truth:
            if key not in result:
                result[key] = np.full(len(radius), np.nan)
        for i in range(len(radius)):
            rh = red[i][0] if i in red else None
            bl = blue[i][0] if i in blue else None
            if rh and rh['winner']:
                result['FA_RH3'][i] = rh['winner']['achieved']
            if bl and bl['winner']:
                winner = bl['winner']
                stats, restored[i] = fits.bl_population(winner, setup, spectra['BL']['scale'][i])
                result['FA_BL'][i] = stats['FA_BL_ACHIEVED']
                for d in 'AB':
                    for stat in fits.BL_STATS:
                        key = f'{d}_{stat}'
                        result[key][i] = stats[key]
            row = dict(branch=branch, bin_id=i, east=x.ravel()[i], north=y.ravel()[i],
                       radius=radius[i], va_interpolated=reference[i, 0], vb_interpolated=reference[i, 1],
                       rh3_flags=','.join(rh['flags']) if rh else 'NOT_FITTED',
                       bl_flags=','.join(bl['flags']) if bl else 'NO_RH3_SOLUTION')
            for key in truth:
                row[f'true_{key}'] = truth[key][i]
                row[key] = result[key][i]
                row[f'error_{key}'] = result[key][i] - truth[key][i]
            rows.append(row)
        weights[branch] = restored
        measures[branch] = result
        valid = np.isfinite(restored).all(axis=(1, 2))
        summaries[branch] = dict(
            usable_bins=int(valid.sum()), failed_bins=np.flatnonzero(~valid),
            excluded_bl_light=light[~valid].sum() / light.sum(),
            bin_errors={key: errors(result[key] - truth[key]) for key in truth
                        if branch != 'A' or key != 'FA_RH3'})
    common = np.logical_and.reduce([np.isfinite(w).all(axis=(1, 2)) for w in weights.values()])
    reference_stats, _, count = aperture_statistics(truth_weights[common], setup)
    paired = {}
    for branch, w in weights.items():
        values, _, _ = aperture_statistics(w[common], setup)
        summaries[branch].update(aperture=values, aperture_errors=differences(values, reference_stats))
    for left, right in ('BA', 'CB', 'CA'):
        paired[f'{left}_minus_{right}'] = differences(summaries[left]['aperture'],
                                                       summaries[right]['aperture'])
    nodes = np.asarray(disk['nodes'])
    node_speed = np.asarray(disk['theta'][5:]).reshape(2, -1).T
    true_speed = rotation(nodes)
    x0, y0, pa, inc, vsys = disk['theta'][:5]
    radii, cosine = global_disk.disk_coordinates(x.ravel()-x0, y.ravel()-y0, pa, inc)
    _, recovered_support = node_support(nodes, radii, cosine * np.sin(np.deg2rad(inc)))
    summary = dict(case=case, input_full=true_aperture, input_common=reference_stats,
                   common_count=count, common_ids=np.flatnonzero(common),
                   excluded_bl_light=light[~common].sum() / light.sum(),
                   interpolation=geometry, recovered_support=recovered_support, disk_flags=disk['flags'],
                   geometry_order=['east', 'north', 'PA', 'inclination', 'Vsys'],
                   input_geometry=[0., 0., 0., 70., 0.], fitted_geometry=disk['theta'][:5],
                   nodes_input=true_speed, nodes_recovered=node_speed,
                   nodes_error=node_speed - true_speed, methods=summaries, paired=paired)
    save_json(out / 'summary.json', summary)
    Table(rows=rows).write(out / 'apertures.ecsv', format='ascii.ecsv', overwrite=True)
    if not count:
        raise RuntimeError('No common BL apertures. Inspect summary.json and the saved fit audits.')
    figures(out, summary, truth, measures, reference, common, spectra)
    return summary


def figures(out, summary, truth, measures, reference, common, spectra):
    """One compact PDF per input case. A never fits a red light fraction."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    label = f"Case {summary['case']}"
    nodes = np.asarray(summary['interpolation']['nodes_arcsec'])
    radius = np.linspace(0, nodes[-1], 400)
    with PdfPages(out / 'recovery.pdf') as pdf:
        fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
        for i, d in enumerate('AB'):
            ax = axes[0, i]
            ax.plot(radius, rotation(radius)[:, i], color='black', label='Input')
            for key, legend, style in [('nodes_input', 'Interpolated input', '--'),
                                       ('nodes_recovered', 'Recovered', '.-')]:
                ax.plot(np.r_[0., nodes], np.r_[0., summary[key][:, i]], style, label=legend)
            ax.set(title=f'Disk {d}', xlabel='Radius (arcsec)', ylabel='Circular speed (km/s)')
            ax.legend(fontsize=8)
            ax = axes[1, i]
            key = 'V' + d
            ax.scatter(truth[key], reference[:, i] - truth[key], s=9, label='Interpolation')
            ax.scatter(truth[key], measures['C'][key] - truth[key], s=9, label='Recovery')
            ax.axhline(0, color='0.6', lw=.7)
            ax.set(xlabel='Input projected velocity (km/s)', ylabel='Signed error (km/s)')
            ax.legend(fontsize=8)
        fig.suptitle(f'{label}   Rotation curves and projected velocities')
        pdf.savefig(fig)
        plt.close(fig)

        def image(ax, values, title, unit, signed=True):
            finite = values[np.isfinite(values)]
            limit = max(abs(finite).max(), 1e-8) if len(finite) else 1.
            im = ax.imshow(values.reshape(24, 10), origin='lower', extent=(-4.2, 4.2, -10.2, 10.2),
                           cmap='RdBu_r' if signed else 'viridis', vmin=-limit if signed else 0.,
                           vmax=limit, interpolation='nearest')
            ax.set(title=title, xlabel='East (″)', ylabel='North (″)')
            fig.colorbar(im, ax=ax, label=unit, shrink=.7)

        fig, axes = plt.subplots(2, 4, figsize=(12, 8), layout='constrained')
        image(axes[0, 0], spectra['BL']['scale'], 'Input BL light', 'Relative flux', False)
        image(axes[0, 1], common.astype(float), 'Common sample', 'Included', False)
        for i, d in enumerate('AB'):
            key = 'V' + d
            image(axes[0, i+2], truth[key], f'Input V, disk {d}', 'km/s')
            image(axes[1, i], measures['C'][key] - truth[key], f'V error, disk {d}', 'km/s')
            image(axes[1, i+2], measures['C']['SIGMA_' + d] - 60., f'σ error, disk {d}', 'km/s')
        fig.suptitle(f'{label}   Full decomposition')
        pdf.savefig(fig)
        plt.close(fig)

        fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
        for ax, (stat, unit) in zip(axes[0], [('LIGHT_AGE_GYR', 'Age (Gyr)'),
                                               ('LIGHT_METAL_DEX', '[M/H] (dex)')]):
            for i, d in enumerate('AB'):
                key = d + '_' + stat
                values = [summary['methods'][b]['aperture'][key] for b in 'ABC']
                ax.scatter(np.arange(3) + (i - .5)*.1, values, label='Disk ' + d, color=f'C{i}')
                ax.axhline(summary['input_common'][key], ls='--', color=f'C{i}', lw=1)
            ax.set_xticks(range(3), list('ABC'))
            ax.set(xlabel='Recovery experiment', ylabel=unit, title='Dashed lines show input values')
            ax.legend()
        separation = abs(truth['VA'] - truth['VB'])
        for ax, key in zip(axes[1], ('FA_BL', 'FA_RH3')):
            for branch in ('ABC' if key == 'FA_BL' else 'BC'):
                ax.scatter(separation, measures[branch][key] - truth[key], label=branch, s=9, alpha=.6)
            ax.axhline(0, color='0.6', lw=.7)
            ax.set(xlabel='Input velocity separation (km/s)', ylabel='Disk A fraction error',
                   title=key.split('_')[1])
            ax.legend()
        fig.suptitle(f"{label}   Populations in {summary['common_count']} common apertures and bin fractions")
        pdf.savefig(fig)
        plt.close(fig)


def manifest(args, case, indices, meta, spectra):
    dependencies = ('global_disk', 'ppxf_grid', 'ppxf_utils', 'templates', 'populations',
                    'script07_fits', 'script07_products', 'rh3_refit')
    inputs = [Path(__file__)] + [ROOT / 'crd_utils' / f'{m}.py' for m in dependencies]
    problem = disk_problem(None)
    return encode(dict(
        case=case, ages_gyr=meta['ages'][np.asarray(indices) // len(meta['metals'])],
        metals_dex=meta['metals'][np.asarray(indices) % len(meta['metals'])],
        xsl=str(args.xsl), xsl_sha256=file_hash(args.xsl),
        code={p.name: file_hash(p) for p in inputs},
        packages={p: version(p) for p in ('numpy', 'scipy', 'ppxf', 'astropy')},
        arm_settings_order=['fit_A', 'reference_A', 'R', 'velscale_kms'], arms=ARMS,
        input_fa={arm: data['light'][0, 0] / data['scale'][0] for arm, data in spectra.items()},
        velocity_grid=GRID, fine_fractions=fits.FRACTIONS, coefficient=args.coefficient,
        optimizer=OPTIMIZER, initial_geometry=START, speed_start=problem.initial_speed,
        bounds=problem.bounds, input_speed=SPEEDS, turnover_arcsec=TURNOVER,
        sigma_kms=60., scale_length_arcsec=5., inclination_deg=70., pa_deg=0.,
        center_arcsec=[0., 0.], systemic_kms=0., grid_shape_yx=[24, 10],
        footprint_arcsec_xy=[8.4, 20.4], sn_weight=50., random_noise=False,
        scalar_recalibration=False, psf=False, interpolation=interpolation_check(problem)[1]))


def run_case(args, case, bases, meta, setups):
    started = time.perf_counter()
    indices = population_ids(meta, case)
    spectra = synthesize(bases, indices, case)
    config = manifest(args, case, indices, meta, spectra)
    out = args.output_dir / f'case_{case}'
    out.mkdir(parents=True, exist_ok=True)
    with runtime.output_lock(out, '.recovery.lock'):
        path = out / 'inputs.json'
        if path.exists():
            if not args.resume:
                raise FileExistsError(f'{out} exists. Use --resume or a different --output-dir.')
            if load_json(path) != config:
                raise ValueError(f'{case}: configuration, code or XSL changed. Use a new output directory.')
        elif any(p.name != '.recovery.lock' for p in out.iterdir()):
            raise FileExistsError(f'{out} has no input manifest. Use a new output directory.')
        else:
            save_json(path, config)
        print(f"Case {case} | input fractions {config['input_fa']}", flush=True)
        # Save representative inputs, including the true separate contributions.
        if not (out / 'examples.npz').exists():
            examples = {}
            for arm, data in spectra.items():
                examples[arm + '_wave'] = setups[arm]['wavelength']
                for d, component in zip('AB', data['components']):
                    examples[arm + '_' + d] = component[[0, 114, 235]]
            temp = out / 'examples.tmp.npz'
            np.savez_compressed(temp, bin_ids=[0, 114, 235], **examples)
            temp.replace(out / 'examples.npz')
        # Only pass observable spectra and assigned uncertainties to the workers.
        observed = {arm: {k: data[k] for k in ('model', 'noise', 'good')}
                    for arm, data in spectra.items()}
        with closing(sqlite3.connect(out / 'bins.sqlite')) as db:
            db.execute('CREATE TABLE IF NOT EXISTS bins (stage TEXT, bid INTEGER, '
                       'audit TEXT, cube BLOB, PRIMARY KEY(stage, bid))')
            with mp.get_context('spawn').Pool(args.workers, initializer=initialize,
                                               initargs=(setups, observed)) as pool:
                methods, disk = recover(pool, db, case, out, args)
        summary = report(case, out, methods, disk, spectra, setups['BL'], indices)
        print(f"Invocation time for case {case}: {runtime.format_duration(time.perf_counter()-started)}")
        print(f"Case {case} | {summary['common_count']}/240 common apertures | {out}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--experiment', required=True, choices=[*map(str, CASES), 'all'],
                        help='Select one population case or all six. Each includes A, B and C.')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--coefficient', type=float, default=6.25e-5, help='Effective Stage 4 curvature coefficient')
    parser.add_argument('--xsl', type=Path, default=DEFAULT_XSL, help='XSL Salpeter NPZ in air wavelengths')
    parser.add_argument('--output-dir', type=Path, default=Path(__file__).resolve().parent / 'phase1')
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    if args.workers < 1 or not np.isfinite(args.coefficient) or args.coefficient < 0:
        parser.error('Use at least one worker and a finite nonnegative coefficient.')
    args.xsl = args.xsl.expanduser().resolve()
    args.output_dir = args.output_dir.expanduser().resolve()
    if not args.xsl.is_file():
        parser.error(f'Provide the XSL archive with --xsl. Missing {args.xsl}')
    logging.basicConfig(level=logging.INFO, format='%(asctime)s | %(message)s')
    cases = list(CASES) if args.experiment == 'all' else [int(args.experiment)]
    meta = populations.load_ssp_metadata(args.xsl, 'air', 'SDSS/g')
    bases = library(args.xsl)
    setups = fit_setups(args.xsl, bases, meta)
    for case in cases:
        run_case(args, case, bases, meta, setups)


if __name__ == '__main__':
    main()
