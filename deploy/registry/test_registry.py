import json
import threading
import urllib.request
from http.server import ThreadingHTTPServer
from registry import Registry, make_handler, LABEL, PREFIX_ANNOTATION, PORT_ANNOTATION

class FakeSource:
  def __init__(self):
    self.svcs, self.slices = [], []

  def add(self, namespace, name, appyter, addresses=('10.0.0.1',), annotations=None, ports=(('http', 5000),)):
    self.svcs.append(dict(
      namespace=namespace, name=name, appyter=appyter, annotations=annotations or {},
      ports=[dict(name=n, port=p) for n, p in ports],
    ))
    self.slices.append(dict(namespace=namespace, service=name, ready_addresses=list(addresses)))

  def services(self): return iter(self.svcs)
  def endpoint_slices(self): return iter(self.slices)

class FakeFetch:
  def __init__(self, responses):
    self.responses, self.calls = responses, []

  def __call__(self, url):
    self.calls.append(url)
    response = self.responses[url]
    if isinstance(response, Exception): raise response
    return response

def url(ns, svc, port, prefix):
  return f"http://{svc}.{ns}.svc:{port}{prefix}static/appyter-catalog.json"

def names(catalog):
  return [a['name'] for a in catalog['appyters']]

def test_lists_ready_appyters_sorted():
  src = FakeSource()
  src.add('appyters', 'appyter-b', 'B')
  src.add('team-x', 'appyter-a', 'A')
  src.add('appyters', 'appyter-down', 'Down', addresses=())
  fetch = FakeFetch({
    url('appyters', 'appyter-b', 5000, '/B/'): dict(name='B'),
    url('team-x', 'appyter-a', 5000, '/A/'): dict(name='A', title='a'),
  })
  catalog = Registry(src, fetch=fetch).reconcile()
  assert names(catalog) == ['A', 'B']
  assert catalog['appyters'][0]['title'] == 'a'
  # services without ready endpoints aren't even queried
  assert not any('Down' in c for c in fetch.calls)

def test_annotations_select_prefix_and_port():
  src = FakeSource()
  src.add('ns', 'svc', 'X', annotations={PREFIX_ANNOTATION: 'X', PORT_ANNOTATION: 'web'}, ports=(('metrics', 9000), ('web', 80)))
  fetch = FakeFetch({url('ns', 'svc', 80, '/X/'): dict(name='X')})
  assert names(Registry(src, fetch=fetch).reconcile()) == ['X']

def test_rejects_prefix_mismatch_and_duplicates():
  src = FakeSource()
  src.add('a', 'one', 'Dup')
  src.add('b', 'two', 'Dup')
  src.add('c', 'three', 'Wrong', annotations={PREFIX_ANNOTATION: '/Elsewhere/'})
  fetch = FakeFetch({
    url('a', 'one', 5000, '/Dup/'): dict(name='Dup', ns='a'),
    url('b', 'two', 5000, '/Dup/'): dict(name='Dup', ns='b'),
    url('c', 'three', 5000, '/Elsewhere/'): dict(name='Wrong'),
  })
  catalog = Registry(src, fetch=fetch).reconcile()
  # the first (by namespace/service) wins, mismatched prefixes are skipped
  assert catalog['appyters'] == [dict(name='Dup', ns='a')]

def test_caches_until_pods_change_and_survives_fetch_errors():
  src = FakeSource()
  src.add('ns', 'svc', 'X')
  u = url('ns', 'svc', 5000, '/X/')
  fetch = FakeFetch({u: dict(name='X', version='1')})
  registry = Registry(src, fetch=fetch)
  registry.reconcile(); registry.reconcile()
  assert len(fetch.calls) == 1
  # a rollout changes the ready pods, so metadata is re-fetched
  src.slices[0]['ready_addresses'] = ['10.0.0.2']
  fetch.responses[u] = dict(name='X', version='2')
  assert registry.reconcile()['appyters'][0]['version'] == '2'
  # transient errors keep the last known metadata
  src.slices[0]['ready_addresses'] = ['10.0.0.3']
  fetch.responses[u] = OSError('connection refused')
  assert registry.reconcile()['appyters'][0]['version'] == '2'
  # a metadata ttl of 0 always re-fetches
  registry.metadata_ttl = 0
  fetch.responses[u] = dict(name='X', version='3')
  assert registry.reconcile()['appyters'][0]['version'] == '3'

def test_removed_appyters_disappear():
  src = FakeSource()
  src.add('ns', 'svc', 'X')
  fetch = FakeFetch({url('ns', 'svc', 5000, '/X/'): dict(name='X')})
  registry = Registry(src, fetch=fetch)
  assert names(registry.reconcile()) == ['X']
  src.svcs.clear(); src.slices.clear()
  assert names(registry.reconcile()) == []
  assert registry._cache == {}

def test_http_endpoints():
  src = FakeSource()
  src.add('ns', 'svc', 'X')
  registry = Registry(src, fetch=FakeFetch({url('ns', 'svc', 5000, '/X/'): dict(name='X')}))
  server = ThreadingHTTPServer(('127.0.0.1', 0), make_handler(registry, interval=10))
  threading.Thread(target=server.serve_forever, daemon=True).start()
  base = f"http://127.0.0.1:{server.server_port}"
  try:
    try:
      urllib.request.urlopen(f"{base}/healthz")
      assert False, 'expected 503 before the first reconciliation'
    except urllib.error.HTTPError as e:
      assert e.code == 503
    registry.reconcile()
    assert urllib.request.urlopen(f"{base}/healthz").status == 200
    with urllib.request.urlopen(f"{base}/appyters.json") as res:
      assert res.headers['Content-Type'] == 'application/json'
      assert json.load(res) == dict(appyters=[dict(name='X')])
  finally:
    server.shutdown()
