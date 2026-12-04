"""
The AR6 pulse responses reproduce the IPCC AR6 emission metrics (Tables 7.15 and 7.SM.7):

- as corrected by the AR6 WGI errata of 7 October 2025 (the parameters of the package), and
- as originally published in 2021, when computed with the 2021 radiative efficiencies of CO2,
  CH4 and N2O, which shows that the errata changes nothing but these three numbers.
"""

import contextlib
import csv
import importlib.util
import os

import numpy as np
import pandas as pd
import pytest

from dynamic_characterization.flows import normalize_cas
from dynamic_characterization.ipcc_ar6 import ar6_core, gases
from dynamic_characterization.ipcc_ar6.radiative_forcing import (
    characterize_co2_ar6,
    make_characterization_function,
)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AR6_TABLE = os.path.join(ROOT, "tests", "data", "ar6_metrics_supplement_cleaned.csv")


def _load_dev_script(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, "dev", f"{name}.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BUILD_AR6_DATA = _load_dev_script("build_ar6_data")

CCF = ar6_core.ccf_parameters("gasser2017_mean")
CO2 = gases.co2()
GWP_HORIZONS = (20.0, 100.0, 500.0)
GTP_HORIZONS = (50.0, 100.0)


def gwp(spec, horizon):
    return float(ar6_core.agwp(spec, horizon) / ar6_core.agwp(CO2, horizon))


def gtp(spec, horizon):
    return float(ar6_core.agtp(spec, horizon) / ar6_core.agtp(CO2, horizon))


def published_tolerance(value):
    """Table 7.SM.7 is rounded to 3 significant figures, small values to 3 decimals."""
    return max(0.01 * abs(value), 6e-4)


def _ar6_rows():
    with open(AR6_TABLE, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        row["CAS"] = normalize_cas(row["CAS"].strip('="'))
    return rows


AR6_ROWS = _ar6_rows()  # Table 7.SM.7 as published in 2021
SF6_CAS = "2551-62-4"
HALOCARBON_ROWS = [row for row in AR6_ROWS if row["CAS"] is not None and row["Lifetime (yr)"]]
# the 2021 Table 7.SM.7 used the Hodnebrog et al. 2020 SF6 lifetime of 3200 yr; the package and the
# corrected table (errata 2025) use the assessed 1000 yr (Section 2.2.4.3)
HALOCARBON_ROWS_SM7_2021 = [row for row in HALOCARBON_ROWS if row["CAS"] != SF6_CAS]

ERRATA_TABLE = os.path.join(ROOT, "tests", "data", "ar6_errata_2025_table_7sm7.csv")
METRICS = ("GWP20", "GWP100", "GWP500", "GTP50", "GTP100")


def _errata_rows():
    with open(ERRATA_TABLE, encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


ERRATA_ROWS = _errata_rows()


def _spec_for(key, ccf=CCF):
    if key == "Methane":
        return gases.ch4("non-fossil", "neutral", ccf=ccf)  # the plain CH4 pulse of Table 7.SM.7
    if key == "Nitrous oxide":
        return gases.n2o(ccf=ccf)
    wanted = key.lower().replace("sulphur", "sulfur")
    (cas,) = [c for c, r in gases.halocarbon_table().items() if wanted in (r["acronym"].lower(), r["name"].lower())]
    return gases.halocarbon(cas, ccf=ccf)


def _metrics(spec):
    return [gwp(spec, h) for h in GWP_HORIZONS] + [gtp(spec, h) for h in GTP_HORIZONS]


def _assert_published(spec, published):
    for name, computed, value in zip(METRICS, _metrics(spec), published):
        assert computed == pytest.approx(value, abs=published_tolerance(value)), name


_CACHED = ("_ar6_co2_component", "_release_as_component", "_co2_grids", "_ccf_on_grid", "_release_on_grid", "annual_cumulative")


def _clear_caches():
    for name in _CACHED:
        getattr(ar6_core, name).cache_clear()


@contextlib.contextmanager
def ar6_2021_radiative_efficiencies():
    """Compute with the radiative efficiencies of the original (2021) AR6 tables (test only)."""
    p = ar6_core.load_parameters()
    keys = (("co2", "radiative_efficiency_W_m2_ppm"), ("ch4", "radiative_efficiency_direct_W_m2_ppb"), ("n2o", "radiative_efficiency_direct_W_m2_ppb"))
    saved = [p[gas][key] for gas, key in keys]
    for (gas, key), value in zip(keys, BUILD_AR6_DATA.radiative_efficiencies_ar6_2021()):
        p[gas][key] = value
    _clear_caches()
    try:
        yield
    finally:
        for (gas, key), value in zip(keys, saved):
            p[gas][key] = value
        _clear_caches()


# --- corrected values: AR6 WGI errata of 7 October 2025 (the package's parameters) ----------


def test_radiative_efficiencies_are_those_of_the_errata():
    """Errata, Chapter 7 p. 1012: 1.39e-5, 3.74e-4 and 3.21e-3 W m-2 ppb-1."""
    p = ar6_core.load_parameters()
    assert p["co2"]["radiative_efficiency_W_m2_ppm"] / 1e3 == pytest.approx(1.39e-5, abs=0.005e-5)
    assert p["ch4"]["radiative_efficiency_direct_W_m2_ppb"] == pytest.approx(3.74e-4, abs=0.005e-4)
    assert p["n2o"]["radiative_efficiency_direct_W_m2_ppb"] == pytest.approx(3.21e-3, abs=0.005e-3)


def test_co2_agwp_and_agtp():
    """Corrected Table 7.SM.7: AGWP 0.0253 / 0.093 / 0.326 pW m-2 yr kg-1, AGTP 0.000445 / 0.00041 pK kg-1."""
    for horizon, value in zip(GWP_HORIZONS, (0.0253e-12, 0.093e-12, 0.326e-12)):
        assert float(ar6_core.agwp(CO2, horizon)) == pytest.approx(value, rel=0.005)
    for horizon, value in zip(GTP_HORIZONS, (0.000445e-12, 0.00041e-12)):
        assert float(ar6_core.agtp(CO2, horizon)) == pytest.approx(value, rel=0.01)


@pytest.mark.parametrize(
    "spec_args, published",
    [
        # corrected Table 7.15 (errata p. 1017): GWP20, GWP100, GWP500, GTP50, GTP100
        ((gases.ch4, ("fossil",)), (77.4, 28.1, 9.5, 12.5, 7.1)),
        ((gases.ch4, ("non-fossil",)), (74.7, 25.3, 6.8, 9.8, 4.4)),
        ((gases.n2o, ()), (267, 267, 127, 283, 228)),
        ((gases.halocarbon, ("75-10-5",)), (2590, 743, 212, 176, 137)),  # HFC-32
        ((gases.halocarbon, ("811-97-2",)), (3990, 1470, 420, 709, 295)),  # HFC-134a
        ((gases.halocarbon, ("75-69-4",)), (8010, 6000, 2020, 6120, 3410)),  # CFC-11
        ((gases.halocarbon, ("75-73-0",)), (5100, 7110, 10200, 7380, 8730)),  # PFC-14
    ],
    ids=["CH4 fossil", "CH4 non-fossil", "N2O", "HFC-32", "HFC-134a", "CFC-11", "PFC-14"],
)
def test_corrected_table_7_15(spec_args, published):
    builder, args = spec_args
    spec = builder(*args, ccf=CCF)
    for name, computed, value in zip(METRICS, _metrics(spec), published):
        # Table 7.15 rounds CH4 to one decimal
        assert computed == pytest.approx(value, abs=max(0.01 * value, 0.05)), name


@pytest.mark.parametrize("row", ERRATA_ROWS, ids=[r["key"] for r in ERRATA_ROWS])
def test_corrected_table_7sm7(row):
    """A sample of 41 rows of the corrected Table 7.SM.7 (errata p. 16 of the SM, incl. SF6 at 1000 yr)."""
    _assert_published(_spec_for(row["key"]), [float(row[m]) for m in METRICS])


def test_every_ar6_halocarbon_is_available():
    missing = [row["Name"] for row in HALOCARBON_ROWS if gases.halocarbon(row["CAS"]) is None]
    assert not missing


# --- original 2021 tables: same method, 2021 radiative efficiencies -------------------------


def test_2021_co2_agwp_and_agtp():
    co2_row = AR6_ROWS[0]
    assert co2_row["Formula"] == "CO2"
    with ar6_2021_radiative_efficiencies():
        for horizon in GWP_HORIZONS:
            published = float(co2_row[f"AGWP{int(horizon)} (W m-2 yr kg-1)"])
            assert ar6_core.agwp(CO2, horizon) == pytest.approx(published, rel=0.005)
        for horizon in GTP_HORIZONS:
            published = float(co2_row[f"AGTP{int(horizon)} (K kg-1)"])
            assert ar6_core.agtp(CO2, horizon) == pytest.approx(published, rel=0.005)


@pytest.mark.parametrize("key, formula", [("Methane", "CH4"), ("Nitrous oxide", "N2O")])
def test_2021_ch4_and_n2o_table_7sm7(key, formula):
    row = next(r for r in AR6_ROWS if r["Formula"] == formula)
    with ar6_2021_radiative_efficiencies():
        _assert_published(_spec_for(key), [float(row[m]) for m in METRICS])


@pytest.mark.parametrize(
    "origin, published",
    [("fossil", (82.5, 29.8, 10.0)), ("non-fossil", (79.7, 27.0, 7.2))],  # 2021 Table 7.15
)
def test_2021_ch4_fossil_and_non_fossil_table_7_15(origin, published):
    with ar6_2021_radiative_efficiencies():
        spec = gases.ch4(origin, ccf=CCF)
        for horizon, value in zip(GWP_HORIZONS, published):
            assert gwp(spec, horizon) == pytest.approx(value, abs=max(0.01 * value, 0.05))


@pytest.mark.parametrize("row", HALOCARBON_ROWS_SM7_2021, ids=[r["Name"] for r in HALOCARBON_ROWS_SM7_2021])
def test_2021_halocarbons_table_7sm7(row):
    with ar6_2021_radiative_efficiencies():
        _assert_published(gases.halocarbon(row["CAS"], ccf=CCF), [float(row[m]) for m in METRICS])


def test_ccf_parameter_sets_are_ordered():
    values = [gwp(gases.ch4(ccf=ar6_core.ccf_parameters(name)), 100.0) for name in ("gasser2017_lower", "gasser2017_mean", "gasser2017_upper")]
    no_ccf = gwp(gases.ch4(ccf=None), 100.0)
    assert no_ccf < values[0] < values[1] < values[2]


def test_ccf_grows_relative_to_direct_forcing():
    """The CCF tail: small at first, larger than the direct CH4 forcing after several decades."""
    with_ccf = gases.ch4("non-fossil", "neutral", ccf=CCF)
    without = gases.ch4("non-fossil", "neutral", ccf=None)
    t = np.array([10.0, 50.0, 100.0])
    share = ar6_core.radiative_forcing(with_ccf, t) / ar6_core.radiative_forcing(without, t) - 1
    assert 0.0 < share[0] < 0.1
    assert share[1] > 0.2
    assert share[2] > 1.0


def test_oxidation_co2_is_the_convolution_of_source_and_co2_response():
    """co2_from_decay (analytic) equals a numerical convolution of the source with the CO2 RF."""
    dt = 0.001
    t = np.arange(0, 100 + dt / 2, dt)
    lifetime = 9.7
    source = np.exp(-t / lifetime) / lifetime
    rf_numeric = np.convolve(source, ar6_core.radiative_forcing(CO2, t))[: t.size] * dt
    rf_analytic = ar6_core.radiative_forcing(ar6_core.co2_from_decay(1.0, lifetime), t)
    assert np.allclose(rf_numeric[1000::1000], rf_analytic[1000::1000], rtol=2e-3)


def test_agtp_is_the_convolution_of_rf_and_temperature_response():
    dt = 0.001
    t = np.arange(0, 100 + dt / 2, dt)
    spec = ar6_core.exponential_spec("test", 1e-13, 12.0)
    q, d = (np.asarray(v) for v in (ar6_core.load_parameters()["temperature_response"][k] for k in "qd"))
    response = sum(qj / dj * np.exp(-t / dj) for qj, dj in zip(q, d))
    numeric = np.convolve(ar6_core.radiative_forcing(spec, t), response)[: t.size] * dt
    assert numeric[-1] == pytest.approx(float(ar6_core.agtp(spec, 100.0)), rel=2e-3)


# --- characterization functions built from the specs ---------------------------------------


class Row:
    def __init__(self, amount=1.0):
        self.date = pd.Timestamp("2024-01-01")
        self.amount = amount
        self.flow = 1
        self.activity = 2


@pytest.mark.parametrize("period", [1, 20, 100, 500])
def test_annual_forcing_adds_up_to_agwp(period):
    func = make_characterization_function(gases.ch4(ccf=CCF))
    result = func(Row(amount=2.0), period)
    assert result.amount.shape == (period,)
    assert result.amount.sum() == pytest.approx(2.0 * func.agwp(period), rel=1e-12)
    cumulative = func(Row(amount=2.0), period, cumulative=True).amount
    assert np.allclose(np.cumsum(result.amount), cumulative)


def test_first_year_is_stamped_at_the_emission_date():
    result = characterize_co2_ar6(Row(), 3)
    assert result.date[0] == np.datetime64("2024-01-01T00:00:00")
    assert result.amount[0] == pytest.approx(float(ar6_core.agwp(CO2, 1.0)))


def test_functions_are_memoized_per_spec():
    assert make_characterization_function(gases.n2o(ccf=CCF)) is make_characterization_function(gases.n2o(ccf=CCF))
    assert make_characterization_function(gases.n2o(ccf=CCF)) is not make_characterization_function(gases.n2o())
