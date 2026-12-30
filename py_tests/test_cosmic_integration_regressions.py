import h5py
import numpy as np
import pytest

from compas_python_utils.cosmic_integration import ClassCOMPAS, FastCosmicIntegration
from compas_python_utils.cosmic_integration.binned_cosmic_integrator.binary_population import generate_mock_population
from compas_python_utils.cosmic_integration.binned_cosmic_integrator.detection_matrix import DetectionMatrix


@pytest.fixture()
def mock_population(tmp_path):
    """Mock population of BBHs with log-uniform metallicities and alternating short / long delay times"""
    np.random.seed(1)
    path = generate_mock_population(
        str(tmp_path / "mock.h5"), n_systems=100, frac_bbh=1.0, frac_bns=0.0, frac_bhns=0.0,
        m1_min=5.0, m1_max=150.0, m2_min=0.1,
    )
    with h5py.File(path, "r+") as f:
        dco = f["BSE_Double_Compact_Objects"]
        n = len(dco["Time"])
        dco["Time"][...] = 0.0
        dco["Coalescence_Time"][...] = np.resize([10.0, 12000.0], n) * np.random.uniform(0.95, 1.05, n)
        dco["Mass(1)"][...] = 30.0 + 1e-3 * np.arange(n)
        dco["Mass(2)"][...] = 25.0 - 1e-3 * np.arange(n) ** 2 / n
        Z = f["BSE_System_Parameters"]["Metallicity@ZAMS(1)"]
        Z[...] = np.exp(np.random.uniform(np.log(1e-4), np.log(0.03), len(Z)))
    return path


@pytest.mark.parametrize("delay_times", [[10.0], [10.0, 12000.0, 12000.0]])
def test_binned_and_fast_integrators_agree(mock_population, tmp_path, delay_times):
    with h5py.File(mock_population, "r+") as f:
        t = f["BSE_Double_Compact_Objects"]["Coalescence_Time"]
        t[...] = np.resize(delay_times, len(t))
    fast, *_ = FastCosmicIntegration.find_detection_rate(mock_population, dco_type="BHBH", sensitivity="O1")
    binned = DetectionMatrix.from_compas_output(
        mock_population, chirp_mass_bins=5, redshift_bins=11, outdir=str(tmp_path), sens="O1"
    )
    assert binned.rate_matrix.sum() == pytest.approx(fast.sum(), rel=0.05)


def test_detection_matrix_metadata_and_plots(mock_population, tmp_path):
    outdir = tmp_path / "new_dir"
    matrix = DetectionMatrix.from_compas_output(
        mock_population, chirp_mass_bins=5, redshift_bins=11, outdir=str(outdir), sens="design",
        dcos_included=["BBH", "NSBH"], save_plots=True,
    )
    assert matrix.sens == "design"
    assert matrix.dcos_included == ["BBH", "NSBH"]
    assert len(list(outdir.glob("*.png"))) == 4


def test_detection_matrix_bootstrap_max_detectable_redshift(mock_population, tmp_path):
    matrix = DetectionMatrix.from_compas_output(
        mock_population, chirp_mass_bins=5, redshift_bins=21, outdir=str(tmp_path), sens="design",
        max_detectable_redshift=2.0, n_bootstrapped_matrices=2,
    )
    high_z = matrix.redshift_bins > 1.05
    assert matrix.rate_matrix[:, high_z].sum() > 0
    assert matrix.bootstrapped_rate_matrices[0][:, high_z].sum() > 0


def test_max_redshift_below_first_star_formation(mock_population):
    rates, *_ = FastCosmicIntegration.find_detection_rate(mock_population, max_redshift=5, redshift_step=0.01)
    assert rates.sum() > 0


def test_wdbh_mask(mock_population):
    with h5py.File(mock_population, "r+") as f:
        f["BSE_Double_Compact_Objects"]["Stellar_Type(1)"][:3] = 11
    data = ClassCOMPAS.COMPASData(mock_population, suppress_reminder=True)
    data.setCOMPASDCOmask(types="WDBH")
    assert data.DCOmask.sum() == 3


def test_calculate_redshift_related_params_rounding():
    _, n_redshifts_detection, *_ = FastCosmicIntegration.calculate_redshift_related_params(
        max_redshift=2.0, max_redshift_detection=0.29, redshift_step=0.01
    )
    assert n_redshifts_detection == 29
