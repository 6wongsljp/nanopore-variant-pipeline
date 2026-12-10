#!/usr/bin/env python3
"""Load the two official ONT v500 checkpoints using the native Clair3 1.0.10 environment."""
import hashlib
import json
import sys
from pathlib import Path


def main():
    model_arg = Path(sys.argv[1]).resolve(strict=True)
    source = Path(__file__).resolve().parents[1] / 'src'
    sys.path.insert(0, str(source))
    from nanopipe.validate import MODEL_NATIVE_RUNTIME, MODEL_SHA256_PINS
    name = model_arg.name
    if name != 'r1041_e82_400bps_sup_v500':
        raise ValueError('Unexpected model directory')
    pins = MODEL_SHA256_PINS[name]
    for file, expected in pins.items():
        path = model_arg / file
        if path.is_symlink() or not path.is_file():
            raise ValueError(f'Missing or symlinked checkpoint: {path}')
        h = hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda: f.read(1 << 20), b''):
                h.update(block)
        if h.hexdigest() != expected:
            raise ValueError(f'Checkpoint hash mismatch: {file}')
    # The Bioconda Clair3 package need not have Python dist-info; check its
    # conda receipt, matching the explicit Linux caller lock.
    meta = Path(sys.prefix) / 'conda-meta' / 'clair3-1.0.10-py39h46983ab_0.json'
    if not meta.is_file():
        raise RuntimeError('Install the pinned Bioconda Clair3 caller environment first')
    # Clair3 installs modules under its bin directory, not into site-packages.
    sys.path.insert(0, str(Path(sys.prefix) / 'bin'))
    import tensorflow as tf
    if tf.__version__ != '2.8.0':
        raise RuntimeError('The verified native runtime uses TensorFlow 2.8.0')
    from clair3.model import Clair3_P, Clair3_F
    from shared.param_p import ont_input_shape as pileup_shape
    from shared.param_f import ont_input_shape as full_shape
    results = {}
    for prefix, classifier, shape, indel in (
        ('pileup', Clair3_P, pileup_shape, False),
        ('full_alignment', Clair3_F, full_shape, True),
    ):
        tf.keras.backend.clear_session()
        model = classifier(add_indel_length=indel, predict=True)
        status = model.load_weights(str(model_arg / prefix))
        value = model(tf.zeros([1] + list(shape), tf.float32), training=False)
        status.expect_partial().assert_existing_objects_matched()
        if not bool(tf.reduce_all(tf.math.is_finite(value))):
            raise ValueError(f'Nonfinite output in {prefix} forward pass')
        results[prefix] = {'all_model_weights_matched': True, 'finite': True,
                           'input_shape': list(shape), 'output_shape': list(value.shape)}
    receipt = {'model': name, 'caller': MODEL_NATIVE_RUNTIME, 'tensorflow': tf.__version__,
               'files': pins, 'results': results, 'load_ok': True,
               'scope': 'synthetic forward passes with pinned real checkpoints; not accuracy data'}
    dest = model_arg / 'load_evidence.json'
    dest.write_text(json.dumps(receipt, indent=2) + '\n')
    print(f'Both Clair3 checkpoints loaded; {dest}')


if __name__ == '__main__':
    main()
