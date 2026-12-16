"""Tests for endpoint-aware Gaia TAP querying."""

import io

import numpy as np
import pytest

from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.time import Time
import astropy.units as u

from exoctk.contam_visibility.gaia_tap import (
    GAIA_TAP_ENDPOINTS,
    NORMALIZED_COLUMNS,
    GaiaFailoverTAP,
    GaiaTAPError,
    _query_statuses,
)
from exoctk.contam_visibility.field_simulator import (
    _target_source_index,
    calculate_current_coordinates,
)


CENTER = SkyCoord(10. * u.deg, 20. * u.deg)


def _native_table(endpoint, source_ids=(30, 10, 20), masked=False):
    """Return a small table using an endpoint's native column names."""

    count = len(source_ids)
    values = {
        'source_id': source_ids,
        'designation': [f'Gaia DR3 {source_id}' for source_id in source_ids],
        'ra': [10.001, 10., 10.001][:count],
        'dec': np.full(count, 20.),
        'ref_epoch': np.full(count, 2016.),
        'pmra': np.arange(count, dtype=float),
        'pmdec': np.arange(count, dtype=float),
        'parallax': np.arange(count, dtype=float),
        'astrometric_excess_noise': np.zeros(count),
        'phot_g_mean_flux': np.full(count, 100.),
        'phot_g_mean_mag': np.full(count, 12.),
        'bp_rp': np.full(count, 1.),
        'teff_gspphot': np.full(count, 5000.),
        'phot_bp_rp_excess_factor': np.full(count, 1.),
        'classprob_dsc_combmod_star': np.asarray(source_ids) / 100.,
        'classprob_dsc_combmod_galaxy': np.asarray(source_ids) / 1000.,
        'classprob_dsc_combmod_quasar': np.asarray(source_ids) / 10000.,
    }
    internal_to_native = {
        internal: native.strip('"') for native, internal in endpoint.columns}
    columns = {}
    for internal, column in values.items():
        native = internal_to_native.get(internal)
        if native is not None:
            columns[native] = column
    table = Table(columns, masked=masked)
    if masked:
        table[internal_to_native['parallax']].mask[0] = True
    return table


@pytest.mark.parametrize(('index', 'fragments'), [
    (0, ('FROM gaiadr3.gaia_source', 'CONTAINS',
         'designation AS designation', 'ra AS ra')),
    (1, ('FROM gaia_dr3.gaia_source', 'q3c_radial_query',
         'designation AS designation', "'t'=")),
    (2, ('FROM "I/355/gaiadr3"', '"Source" AS source_id',
         '"DR3Name" AS designation', '"RA_ICRS"', '"DE_ICRS"')),
])
def test_endpoint_native_query_construction(index, fragments):
    """Each service receives its own table, columns, and cone syntax."""

    query = GAIA_TAP_ENDPOINTS[index].build_query(10., 20., 0.1)

    assert 'SELECT *' not in query
    assert all(fragment in query for fragment in fragments)


@pytest.mark.parametrize('endpoint', GAIA_TAP_ENDPOINTS)
def test_endpoint_results_share_normalized_schema(endpoint):
    """Native endpoint tables normalize to one forward-compatible contract."""

    native = _native_table(endpoint)
    result = GaiaFailoverTAP._normalize(native, endpoint, CENTER)

    assert result.colnames == list(NORMALIZED_COLUMNS) + ['dist']
    assert all(name in result.colnames for name in (
        'classprob_dsc_combmod_star',
        'classprob_dsc_combmod_galaxy',
        'classprob_dsc_combmod_quasar'))


@pytest.mark.parametrize('endpoint', GAIA_TAP_ENDPOINTS)
def test_dsc_probabilities_remain_associated_with_source_ids(endpoint):
    """Renaming and deterministic sorting do not misalign DSC values."""

    result = GaiaFailoverTAP._normalize(
        _native_table(endpoint), endpoint, CENTER)
    probabilities = dict(zip(
        result['source_id'], result['classprob_dsc_combmod_star']))

    assert probabilities == {10: 0.1, 20: 0.2, 30: 0.3}


@pytest.mark.parametrize('endpoint', GAIA_TAP_ENDPOINTS)
def test_designations_remain_associated_with_source_ids(endpoint):
    """Plot labels survive endpoint normalization and deterministic sorting."""

    result = GaiaFailoverTAP._normalize(
        _native_table(endpoint), endpoint, CENTER)

    assert dict(zip(result['source_id'], result['designation'])) == {
        10: 'Gaia DR3 10', 20: 'Gaia DR3 20', 30: 'Gaia DR3 30'}


@pytest.mark.parametrize('endpoint', GAIA_TAP_ENDPOINTS)
def test_masked_values_remain_masked(endpoint):
    """Native nulls and unavailable optional fields stay masked."""

    result = GaiaFailoverTAP._normalize(
        _native_table(endpoint, masked=True), endpoint, CENTER)
    row = np.flatnonzero(result['source_id'] == 30)[0]

    assert np.ma.is_masked(result['parallax'][row])
    if endpoint.name == 'TAPVizieR':
        assert np.all(result['ref_epoch'] == 2016.)
        assert not np.any(np.ma.getmaskarray(result['ref_epoch']))


def test_vizier_supplies_fixed_gaia_dr3_reference_epoch():
    """Every TAPVizieR source receives the catalog-level J2016.0 epoch."""

    endpoint = GAIA_TAP_ENDPOINTS[2]
    result = GaiaFailoverTAP._normalize(
        _native_table(endpoint, source_ids=(11, 22, 33)), endpoint, CENTER)

    assert result['ref_epoch'].dtype.kind == 'f'
    assert np.all(np.isfinite(result['ref_epoch']))
    assert dict(zip(result['source_id'], result['ref_epoch'])) == {
        11: 2016., 22: 2016., 33: 2016.}


def test_vizier_proper_motion_propagates_from_j2016():
    """Omitted native epoch metadata does not skip proper-motion handling."""

    endpoint = GAIA_TAP_ENDPOINTS[2]
    native = _native_table(endpoint, source_ids=(11,))
    native['RA_ICRS'] = [10.]
    native['DE_ICRS'] = [0.]
    native['pmRA'] = [360000.]
    native['pmDE'] = [180000.]
    result = GaiaFailoverTAP._normalize(native, endpoint, CENTER)

    ra, dec = calculate_current_coordinates(
        result['ra'][0], result['dec'][0], result['pmra'][0],
        result['pmdec'][0], result['ref_epoch'][0], target_date=2026)

    elapsed_years = (
        Time('2026-01-01') - Time('2016-01-01')).to_value(u.year)
    assert ra == pytest.approx(10. + 0.1 * elapsed_years)
    assert dec == pytest.approx(0.05 * elapsed_years)


def test_all_endpoints_identify_same_moving_target():
    """J2016.0 normalization preserves high-proper-motion target matching."""

    target_id = 101
    input_coordinate = SkyCoord(10. * u.deg, 20. * u.deg)
    catalog_ra = 10. + 3600. / 3.6e6 * 16. / np.cos(np.deg2rad(20.))
    normalized = []
    for endpoint in GAIA_TAP_ENDPOINTS:
        native = _native_table(endpoint, source_ids=(target_id, 202))
        internal_to_native = {
            internal: native_name.strip('"')
            for native_name, internal in endpoint.columns}
        native[internal_to_native['ra']] = [catalog_ra, 10.001]
        native[internal_to_native['dec']] = [20., 20.]
        native[internal_to_native['pmra']] = [3600., 0.]
        native[internal_to_native['pmdec']] = [0., 0.]
        normalized.append(GaiaFailoverTAP._normalize(
            native, endpoint, input_coordinate))

    identified = [
        table['source_id'][_target_source_index(table, input_coordinate)]
        for table in normalized]
    assert identified == [target_id] * len(GAIA_TAP_ENDPOINTS)


def test_target_matching_accepts_gaia_epoch_coordinates():
    """A modern coordinate must not be back-propagated before matching."""

    target_coordinate = SkyCoord(330.844543 * u.deg, 67.4986773 * u.deg)
    sources = Table({
        'source_id': [2220012421429387008, 2220012421430629632],
        'ra': [330.84183971529575, 330.8447357837603],
        'dec': [67.49661367184648, 67.4986360849342],
        'pmra': [0., 531.3100127010185],
        'pmdec': [0., -296.3568208015839],
        'ref_epoch': [2016., 2016.],
    })

    target_index = _target_source_index(
        sources, target_coordinate, input_epoch=2016)

    assert sources['source_id'][target_index] == 2220012421430629632


def test_rows_sort_by_distance_then_source_id():
    """Equal angular separations use source ID as a stable tie breaker."""

    endpoint = GAIA_TAP_ENDPOINTS[0]
    native = _native_table(endpoint, source_ids=(30, 10, 20))
    native['ra'] = [10.001, 10., 10.001]
    result = GaiaFailoverTAP._normalize(native, endpoint, CENTER)

    assert list(result['source_id']) == [10, 20, 30]


@pytest.mark.parametrize('column', ('phot_g_mean_flux', 'designation'))
def test_missing_required_core_column_is_rejected(column):
    """A malformed result cannot pass adapter schema validation."""

    endpoint = GAIA_TAP_ENDPOINTS[0]
    native = _native_table(endpoint)
    native.remove_column(column)

    with pytest.raises(GaiaTAPError, match=column):
        GaiaFailoverTAP._normalize(native, endpoint, CENTER)


@pytest.mark.parametrize('failure_count, expected_endpoint', [
    (1, 'NOIRLab'),
    (2, 'TAPVizieR'),
    (3, 'IRSA'),
    (4, 'AIP'),
])
def test_query_region_fails_over_to_next_endpoint(
        monkeypatch, failure_count, expected_endpoint):
    """Transport/schema failures advance through endpoint priority order."""

    adapter = GaiaFailoverTAP(max_retries=1)
    attempts = []

    def run(endpoint, query):
        attempts.append(endpoint.name)
        if len(attempts) <= failure_count:
            raise GaiaTAPError('synthetic failure')
        return _native_table(endpoint)

    monkeypatch.setattr(adapter, '_run_query', run)
    result = adapter.query_region(CENTER, 1. * u.arcmin)

    assert attempts[-1] == expected_endpoint
    assert adapter.last_endpoint == next(
        item.url for item in GAIA_TAP_ENDPOINTS
        if item.name == expected_endpoint)
    assert len(result) == 3


def test_all_endpoint_failures_are_summarized(monkeypatch):
    """Total failure reports every service and retains exception chaining."""

    adapter = GaiaFailoverTAP(max_retries=1)

    def fail(endpoint, query):
        raise GaiaTAPError(f'{endpoint.name} unavailable')

    monkeypatch.setattr(adapter, '_run_query', fail)
    with pytest.raises(GaiaTAPError) as caught:
        adapter.query_region(CENTER, 1. * u.arcmin)

    assert all(endpoint.name in str(caught.value)
               for endpoint in GAIA_TAP_ENDPOINTS)
    assert caught.value.__cause__ is not None


class _Response:
    def __init__(self, text='', content=None, status=200, headers=None,
                 url='https://example.test/async'):
        self.text = text
        self.content = text.encode() if content is None else content
        self.status_code = status
        self.headers = headers or {}
        self.url = url
        self.ok = status < 400

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f'HTTP {self.status_code}')


class _Session:
    def __init__(self, responses=()):
        self.responses = iter(responses)
        self.calls = []

    def get(self, url, **kwargs):
        self.calls.append(('get', url, kwargs))
        return next(self.responses)

    def post(self, url, **kwargs):
        self.calls.append(('post', url, kwargs))
        return next(self.responses)


@pytest.mark.parametrize('phase', ('ERROR', 'ABORTED'))
def test_terminal_tap_failure_phases_are_rejected(phase):
    """Terminal unsuccessful UWS phases fail without fetching a result."""

    session = _Session((
        _Response(text=phase),
        _Response(text='service detail'),
    ))
    adapter = GaiaFailoverTAP(session=session, max_polls=1)

    with pytest.raises(GaiaTAPError, match=phase):
        adapter._poll_job('https://example.test/job/1')


def test_polling_timeout_is_finite():
    """A perpetually executing UWS job reaches the configured timeout."""

    session = _Session((_Response(text='EXECUTING'),) * 2)
    adapter = GaiaFailoverTAP(
        session=session, max_polls=2, poll_interval=0)

    with pytest.raises(TimeoutError, match='polling timeout'):
        adapter._poll_job('https://example.test/job/1')


def test_missing_result_resource_is_rejected():
    """A completed job must expose a retrievable result resource."""

    adapter = GaiaFailoverTAP(
        session=_Session((_Response(status=404),)))

    with pytest.raises(GaiaTAPError, match='no result resource'):
        adapter._fetch_result('https://example.test/job/1')


def _votable(rows, status=None):
    """Return a minimal VOTable body, optionally with a QUERY_STATUS INFO."""

    info = (f'<INFO name="QUERY_STATUS" value="{status}"/>'
            if status else '')
    body = ''.join(f'<TR><TD>{a}</TD><TD>{b}</TD></TR>' for a, b in rows)
    return (
        '<?xml version="1.0"?><VOTABLE version="1.4" '
        'xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE '
        'type="results">' + info + '<TABLE>'
        '<FIELD name="source_id" datatype="long"/>'
        '<FIELD name="phot_g_mean_flux" datatype="double"/>'
        '<DATA><TABLEDATA>' + body + '</TABLEDATA></DATA></TABLE>'
        '</RESOURCE></VOTABLE>').encode()


@pytest.mark.parametrize('content, expected', [
    (b'<INFO name="QUERY_STATUS" value="OK"/>', ['OK']),
    (b'<INFO value="overflow" name="QUERY_STATUS">', ['OVERFLOW']),
    (b'<info\n  name="QUERY_STATUS"\n  value="ERROR"\n/>', ['ERROR']),
    # The value of an unrelated INFO tag must not be mistaken for the status
    (b'<INFO name="Other" value="x"/><INFO name="QUERY_STATUS" value="OK"/>',
     ['OK']),
    (b'<INFO name="Other" value="x"/>', []),
    (b'<INFO name="QUERY_STATUS"/>', []),
])
def test_query_statuses(content, expected):
    assert _query_statuses(content) == expected


def test_votable_result_is_parsed():
    """Services that ignore FORMAT=csv and return a VOTable still work."""

    adapter = GaiaFailoverTAP(session=_Session((
        _Response(content=_votable([(1, 2.5), (2, 3.5)], status='OK')),)))

    table = adapter._fetch_result('https://example.test/job/1')

    assert list(table['source_id']) == [1, 2]
    assert list(table['phot_g_mean_flux']) == [2.5, 3.5]


def test_csv_result_is_still_parsed():
    adapter = GaiaFailoverTAP(session=_Session((
        _Response(text='source_id,phot_g_mean_flux\n1,2.5\n'),)))

    assert list(adapter._fetch_result('https://example.test/job/1')[
        'source_id']) == [1]


def test_fits_result_is_parsed():
    """IRSA returns full-precision values only in FITS."""

    buffer = io.BytesIO()
    Table({'source_id': [1, 2], 'phot_g_mean_flux': [2.5, 3.5]}).write(
        buffer, format='fits')
    adapter = GaiaFailoverTAP(session=_Session((
        _Response(content=buffer.getvalue()),)))

    table = adapter._fetch_result('https://example.test/job/1')

    assert list(table['source_id']) == [1, 2]
    assert list(table['phot_g_mean_flux']) == [2.5, 3.5]
    # FITS columns are big-endian
    assert all(table[name].dtype.isnative for name in table.colnames)


def test_votable_columns_use_names_rather_than_ids():
    """A VOTable whose field IDs differ from names keeps the requested names."""

    body = _votable([(1, 2.5)]).replace(
        b'<FIELD name="source_id"', b'<FIELD ID="datalinkID" name="source_id"')
    adapter = GaiaFailoverTAP(session=_Session((_Response(content=body),)))

    assert 'source_id' in adapter._fetch_result(
        'https://example.test/job/1').colnames


@pytest.mark.parametrize('endpoint, expected', [
    (GAIA_TAP_ENDPOINTS[0], 'csv'),
    (next(e for e in GAIA_TAP_ENDPOINTS if e.name == 'IRSA'), 'fits'),
])
def test_each_endpoint_requests_its_result_format(endpoint, expected):
    """The submitted job asks for the endpoint's own result format."""

    session = _Session((_Response(
        status=303, headers={'Location': '/tap/async/1'},
        url=f'{endpoint.url}/async'), _Response()))
    GaiaFailoverTAP(session=session)._submit_async_job(endpoint, 'SELECT 1')

    assert session.calls[0][2]['data']['FORMAT'] == expected


def test_text_columns_with_null_values_become_masked_floats():
    """AIP declares nullable numeric columns as text and writes "NULL"."""

    endpoint = next(e for e in GAIA_TAP_ENDPOINTS if e.name == 'AIP')
    native = _native_table(endpoint)
    native['pmra'] = ['1.5', 'NULL', '-2.25']
    native['ref_epoch'] = np.full(3, 2016)

    result = GaiaFailoverTAP._normalize(native, endpoint, CENTER)
    row = np.flatnonzero(result['source_id'] == 10)[0]

    assert result['pmra'].dtype == np.float64
    assert np.ma.is_masked(result['pmra'][row])
    assert sorted(np.ma.compressed(result['pmra'])) == [-2.25, 1.5]
    assert result['ref_epoch'].dtype == np.float64


@pytest.mark.parametrize('status, message', [
    ('OVERFLOW', 'truncated'),
    ('ERROR', 'error document'),
])
def test_unusable_votable_status_is_rejected(status, message):
    """Truncated or failed results must fail over instead of dropping sources."""

    adapter = GaiaFailoverTAP(session=_Session((
        _Response(content=_votable([(1, 2.5)], status=status)),)))

    with pytest.raises(GaiaTAPError, match=message):
        adapter._fetch_result('https://example.test/job/1')


def test_malformed_table_is_rejected_before_find_sources(monkeypatch):
    """A parseable but unexpected table cannot become simulator input."""

    adapter = GaiaFailoverTAP(
        endpoints=(GAIA_TAP_ENDPOINTS[0],), max_retries=1)
    monkeypatch.setattr(
        adapter, '_run_query', lambda endpoint, query: Table({'not': [1]}))

    with pytest.raises(GaiaTAPError, match='missing required Gaia columns'):
        adapter.query_region(CENTER, 1. * u.arcmin)


def test_noirlab_uses_native_job_start_sequence():
    """NOIRLab receives its phase URL and explicit UWS start request."""

    endpoint = GAIA_TAP_ENDPOINTS[1]
    created = _Response(
        status=303, headers={'Location': '/tap/async/42'},
        url=f'{endpoint.url}/async?PHASE=RUN')
    session = _Session((created, _Response()))
    adapter = GaiaFailoverTAP(session=session)

    job_url = adapter._submit_async_job(endpoint, 'SELECT source_id')

    assert job_url == 'https://datalab.noirlab.edu/tap/async/42'
    assert session.calls[0][1].endswith('/async?PHASE=RUN')
    assert 'PHASE' not in session.calls[0][2]['data']
    assert session.calls[1][1].endswith('/tap/async/42/phase')
    assert session.calls[1][2]['data'] == {'PHASE': 'RUN'}
