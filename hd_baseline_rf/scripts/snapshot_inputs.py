"""Hash inputs and original source code without modifying them (run remotely)."""
from pathlib import Path
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = Path('/mnt/senzailab/Kai/#Recording/m19/260827')
paths = []
for sid in (9, 10):
    p = DATA / f'260827_{sid}'
    paths += [p / x for x in ('data/processed/head_direction.json', 'data/probeA/adc_spike_time.npy')]
    paths += [p / f'kilosort/ProbeA/kilosort_{sid}' / x for x in ('cluster_KSLabel.tsv', 'spike_clusters.npy', 'templates.npy')]
    paths += [p / '260827/Record Node 102/experiment1/recording1/continuous/OneBox-107.OneBox-ADC' / x for x in ('continuous.dat', 'timestamps.npy')]
p = DATA / '260827_10'
paths += [p / x for x in ('260827.mat', '260827.calib', 'data/on_list_times.npy', 'data/hd_trials_times.npy', 'data/position_trials_time.npy')]
paths += list((p / 'data/rfmapping/good/-100_400_1ms/ProbeA').glob('*.rfmap'))
paths += list((p / 'data/rfmapping/good/-100_400_1ms/ProbeA').glob('*.csv'))
paths += list(Path('/mnt/ssd4.1/Matlab').glob('*.m')) + list(Path('/mnt/ssd4.1/Matlab/Utils').glob('*.m'))
paths += list(Path('/home/kai/Developer/rfmapping_gui/python').glob('*.py'))
paths += list(Path('/home/kai/Developer/rfmapping_gui/python/rfmapping_viewer').glob('*.py'))

def record(path):
    with path.open('rb') as stream:
        digest = hashlib.file_digest(stream, 'sha256').hexdigest()
    stat = path.stat()
    return dict(path=str(path), sha256=digest, size=stat.st_size, mtime_ns=stat.st_mtime_ns)

manifest = ROOT / 'provenance/remote_inputs_sha256.json'
if sys.argv[1] == 'create':
    assert not manifest.exists()
    manifest.write_text(json.dumps([record(p) for p in paths], indent=2) + '\n')
    print(f'Recorded {len(paths)} source files')
elif sys.argv[1] == 'verify':
    before = json.loads(manifest.read_text())
    differences = [r['path'] for r in before if record(Path(r['path'])) != r]
    (ROOT / 'qa/source_integrity.json').write_text(json.dumps(dict(checked=len(before), unchanged=not differences, differences=differences), indent=2)+'\n')
    assert not differences, differences
    print(f'PASS: {len(before)} original files unchanged (SHA256, size and mtime)')
