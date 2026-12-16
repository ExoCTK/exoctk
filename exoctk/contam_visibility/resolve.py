"""Resolve target names to SIMBAD coordinates, failing over between mirrors."""

import logging

import numpy as np
import requests
from astropy.table import Table

# SIMBAD TAP services in order of preference. The US (Harvard) mirror is tried
# first, then the South African (IDIA) mirror, then the original CDS service
# in Strasbourg. See https://simbad.u-strasbg.fr/ for the list of mirrors.
SIMBAD_TAP_URLS = (
    ("Harvard", "https://simbad.cfa.harvard.edu/simbad/sim-tap"),
    ("IDIA", "https://simbad.idia.ac.za/simbad/sim-tap"),
    ("CDS", "https://simbad.cds.unistra.fr/simbad/sim-tap"),
)

# The service that most recently answered a query, per process
_last_responding_url = None


class SimbadTAPError(RuntimeError):
    """The target could not be queried at any of the SIMBAD TAP services."""


def _adql_string(value):
    """Escape a value for use inside a single-quoted ADQL string."""
    return str(value).replace("'", "''")


def _query_coordinates(url, target_name, timeout):
    """Query a single SIMBAD TAP service for a target's ICRS coordinates.

    Returns
    -------
    tuple of float or None
        Right ascension and declination in decimal degrees, or ``None`` if the
        service does not know the target.
    """

    query = (
        "SELECT basic.ra, basic.dec FROM basic "
        "JOIN ident ON basic.oid = ident.oidref "
        f"WHERE ident.id = '{_adql_string(target_name)}'")
    response = requests.post(
        f"{url}/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
              "QUERY": query},
        timeout=timeout)
    response.raise_for_status()

    # A service that is up but unhealthy can answer with an HTML or VOTable
    # error document, which must trigger a failover instead of a failed parse
    try:
        table = Table.read(response.text, format="ascii.csv")
    except Exception as exc:
        raise SimbadTAPError(f"malformed TAP result: {exc}") from exc
    if not {"ra", "dec"}.issubset(table.colnames):
        raise SimbadTAPError(
            f"unexpected TAP result columns: {table.colnames}")

    for row in table:
        ra, dec = float(row["ra"]), float(row["dec"])
        if np.isfinite(ra) and np.isfinite(dec):
            return ra, dec
    return None


def resolve_target(target_name, servers=None, timeout=10):
    """Resolve a target to its SIMBAD ICRS/J2000 coordinates.

    The SIMBAD TAP services are tried in order, moving on to the next one if a
    service is unreachable, times out, or returns an error.

    Parameters
    ----------
    target_name : str
        Target identifier accepted by SIMBAD's basic identifier query.
    servers : str or sequence of str, optional
        Base URL(s) of the SIMBAD TAP services to try, in order. Defaults to
        the Harvard (US), IDIA (South Africa), and CDS (Strasbourg) services.
    timeout : float, default 10
        Seconds to wait for each service to connect and respond.

    Returns
    -------
    tuple of float
        Right ascension and declination in decimal degrees.

    Raises
    ------
    ValueError
        If SIMBAD cannot resolve ``target_name``.
    SimbadTAPError
        If none of the SIMBAD services could be queried.
    """

    global _last_responding_url

    if servers is None:
        servers = SIMBAD_TAP_URLS
    elif isinstance(servers, str):
        servers = (servers,)
    servers = [(url, url) if isinstance(url, str) else url for url in servers]

    # Try the service that last answered first so that an unresponsive service
    # only costs one timeout instead of one for every lookup
    servers.sort(key=lambda server: server[1] != _last_responding_url)

    errors = []
    last_error = None
    for name, url in servers:
        logging.info("[SIMBAD TAP] Attempting %s (%s)", name, url)
        try:
            coordinate = _query_coordinates(url, target_name, timeout)
        except (requests.RequestException, SimbadTAPError) as exc:
            last_error = exc
            reason = " ".join(str(exc).split()) or type(exc).__name__
            errors.append(f"{name}: {reason}")
            logging.warning("[SIMBAD TAP] %s failed: %s", name, reason)
            continue

        _last_responding_url = url

        # A service that answered but does not know the target is final
        if coordinate is None:
            raise ValueError(f"SIMBAD could not resolve '{target_name}'.")
        return coordinate

    raise SimbadTAPError(
        f"All SIMBAD TAP services failed: {'; '.join(errors)}") from last_error
