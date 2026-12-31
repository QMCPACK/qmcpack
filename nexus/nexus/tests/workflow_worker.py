"""Tiny standard-library application; invoked as an actual child process."""

import json
import os
import sys
import time
from pathlib import Path


def main():
    input_file, output_file = map(Path, sys.argv[1:])
    payload = json.loads(input_file.read_text())
    event = {'event': 'application_start', 'label': payload['label'], 'pid': os.getpid()}
    with Path(payload['event_log']).open('a') as stream:
        stream.write(json.dumps(event) + '\n')
    gate = payload.get('gate')
    deadline = time.monotonic() + 60
    while (gate is not None and len(gate)>0) and not Path(gate).exists():
        if time.monotonic() > deadline:
            raise TimeoutError('Application test gate timed out')
        time.sleep(0.01)
    if payload['fail']:
        raise RuntimeError('Requested application failure: ' + payload['label'])

    artifacts = {}
    for producer, filename in payload['artifact_inputs'].items():
        data = json.loads(Path(filename).read_text())
        if data['label'] != producer:
            raise ValueError('Artifact belongs to the wrong producer')
        artifacts[producer] = {'path': filename, 'value': data['value']}
    result = {
        'label': payload['label'],
        'value': payload['seed'] + sum(payload['scalar_inputs'].values())
                 + sum(data['value'] for data in artifacts.values()),
        'scalar_inputs': payload['scalar_inputs'],
        'artifact_inputs': artifacts,
    }
    if 'NEXUS_COMMAND_PAYLOAD' in os.environ:
        result['command_value'] = os.environ['NEXUS_COMMAND_PAYLOAD']
    output_file.write_text(json.dumps(result, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
