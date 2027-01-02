"""
Tests for how pseudonym_generator retries its ClinGen Allele Registry request.

Nothing here contacts ClinGen: requests.post and time.sleep are both mocked.
"""

from email.utils import formatdate
from unittest.mock import patch
import time

import pytest
import requests

from variant_assembly import pseudonym_generator as pg

URL = 'http://registry.test/alleles?file=hgvs'


def _response(status, body=b'[]', headers=None):
    # A real Response, since its truthiness depends on the status code
    resp = requests.Response()
    resp.status_code = status
    resp._content = body
    resp.headers.update(headers or {})
    return resp


@pytest.fixture
def run():
    """Call _perform_request against a list of canned outcomes."""
    def _run(outcomes):
        with patch.object(pg.requests, 'post', side_effect=outcomes) as post, \
                patch.object(pg.time, 'sleep') as sleep:
            try:
                result = pg._perform_request(URL, 'data')
            except SystemExit as e:
                result = e
        return result, post.call_count, [c.args[0] for c in sleep.call_args_list]
    return _run


def test_success_needs_one_request(run):
    assert run([_response(200, b'[{"@id": "x"}]')]) == ([{'@id': 'x'}], 1, [])


@pytest.mark.parametrize('status', [429, 500, 503])
def test_persistent_error_stops_after_max_tries(run, status):
    # The extra outcomes would be consumed if the attempt limit were ignored
    result, posts, sleeps = run([_response(status, b'error code: 1015')] * (pg.MAX_TRIES + 20))
    assert isinstance(result, SystemExit) and result.code == 1
    assert posts == pg.MAX_TRIES
    assert sleeps == [30, 60, 120, 240]


def test_recovers_after_rate_limit_and_connection_error(run):
    result, posts, sleeps = run(
        [_response(429), requests.exceptions.ConnectionError('reset'), _response(200)])
    assert (result, posts, sleeps) == ([], 3, [30, 60])


def test_client_error_is_not_retried(run):
    result, posts, sleeps = run([_response(413, b'<html>too large</html>')] * 3)
    assert isinstance(result, SystemExit) and result.code == 1
    assert (posts, sleeps) == (1, [])


def test_retry_after_seconds_is_respected(run):
    _, _, sleeps = run([_response(429, headers={'Retry-After': '300'}), _response(200)])
    assert sleeps == [300]


def test_retry_after_date_is_respected(run):
    date = formatdate(time.time() + 600, usegmt=True)
    _, _, sleeps = run([_response(429, headers={'Retry-After': date}), _response(200)])
    assert sleeps == [pytest.approx(600, abs=5)]


def test_exits_when_asked_to_wait_too_long(run):
    result, posts, sleeps = run([_response(429, headers={'Retry-After': '86400'})] * 3)
    assert isinstance(result, SystemExit) and result.code == 1
    assert (posts, sleeps) == (1, [])


def test_batches_are_small_paced_and_kept_in_order():
    ids = [f'v{i}' for i in range(2 * pg.MAX_CHUNK_SIZE + 1)]
    with patch.object(pg, '_perform_request', side_effect=lambda url, data: data.split('\n')) as request, \
            patch.object(pg.time, 'sleep') as sleep:
        result = pg._query_clingen_allele_registry(ids, URL)
    # process_rows pairs results with variants by position
    assert result == ids
    assert [len(c.args[1].split('\n')) for c in request.call_args_list] == [2000, 2000, 1]
    assert [c.args[0] for c in sleep.call_args_list] == [pg.CHUNK_DELAY] * 2
