"""Pinned NC650 cold-seven heads for scoring normalized pairs, not reactions."""

from dataclasses import dataclass
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np

from . import ezs650_runtime as runtime


# Release 2026-12-21. Index by fold; never select a model by test performance.
CHECKPOINT_SHA256 = (
    "62fa7e1979b538c420cc5d8f7c039a43fda50aaa4b36cd9df2c42b5fa6da85ef",
    "b1537fe482694b1e85194f4d8b78b6be7f492ade11bc3afe92bb8deb52e85546",
    "729ef33d271212ab44cbcb375754eba9f816025983676818989eb6c0d1412a4a",
    "59bda874f20bdbd49e0b010a156ef3391239618b3af607cb8bd0bc89ce1746b0",
)
_ORIGIN = dict(cohort="cold-seven", variant="enhanced", seed=3407,
               parent_sha256=None, inference_precision="fp32")


@dataclass(frozen=True)
class _Ensemble:
    models: tuple
    thresholds: tuple
    device: str

    @property
    def metadata(self):
        return dict(**_ORIGIN, features=list(runtime.SCHEMA), device=self.device, folds=[
            dict(fold=i, checkpoint_sha256=digest, threshold=self.thresholds[i])
            for i, digest in enumerate(CHECKPOINT_SHA256)
        ])

    def score(self, frame, cache, resources, *, windowed=False):
        """Return one probability per input position and fold, with no pooling or vote."""
        if frame.empty:
            return np.empty((0, len(self.models)), dtype=np.float32)
        options = {"windowed": True} if windowed else {}
        bank = runtime.PairBank(frame, self.device, cache, resources, **options)
        indices = np.arange(len(frame))
        batch_size = max(1, min(32, 8192 // max(map(len, frame.sequence)))) if windowed else 128
        scores = np.stack([runtime.predict(model, bank, indices, batch_size=batch_size)
                           for model in self.models], axis=1)
        if (scores.shape != (len(frame), len(self.models)) or not np.isfinite(scores).all()
                or (scores < 0).any() or (scores > 1).any()):
            raise ValueError("Expected one finite probability per NC650 pair and fold")
        return scores


def load_ensemble(model_dir, device):
    """Load the complete four-fold release or fail before computing any features."""
    models, thresholds = [], []
    for fold, expected in enumerate(CHECKPOINT_SHA256):
        path = Path(model_dir) / f"fold{fold}" / "enhanced" / "model.pt"
        raw = path.read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise ValueError(f"NC650 checkpoint SHA-256 mismatch for fold {fold}: {path}")
        # Deserialize the exact verified bytes; do not reopen the file after checking.
        model, threshold = runtime.load_model(BytesIO(raw), device, expected=dict(_ORIGIN, fold=fold))
        models.append(model)
        thresholds.append(threshold)
    return _Ensemble(tuple(models), tuple(thresholds), str(device))
