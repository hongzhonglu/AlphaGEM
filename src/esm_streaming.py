"""Run ESM1b in float32 while keeping only one encoder layer on CUDA at a time."""

from contextlib import contextmanager
import fcntl
from math import isfinite
from pathlib import Path
from time import monotonic, sleep

import torch


STREAM_RECIPE = {"execution": "cuda-layer-stream-fp32-v1", "token_budget": 4096}
MIN_FREE_MIB = 2048
PROCESS_CAP_MIB = 1536
_DEVICE_LOCK = Path(__file__).resolve().parents[1] / "temp" / ".esm-fp32-stream.lock"


@contextmanager
def streamed_device_lock(blocking=True, *, wait_seconds=0):
    """Serialize AlphaGEM's streamed CUDA runs on this workstation."""
    if not isfinite(wait_seconds) or wait_seconds < 0 or (blocking and wait_seconds):
        raise ValueError("wait_seconds requires nonblocking mode and a finite nonnegative duration")
    _DEVICE_LOCK.parent.mkdir(exist_ok=True)
    with _DEVICE_LOCK.open("a", encoding="utf-8") as handle:
        if blocking:
            fcntl.flock(handle, fcntl.LOCK_EX)
        else:
            end = monotonic() + wait_seconds
            while True:
                try:
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    remaining = end - monotonic()
                    if remaining <= 0:
                        yield False
                        return
                    sleep(min(1, remaining))
        try:
            yield True
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


class StreamedLayer(torch.nn.Module):
    def __init__(self, layer):
        super().__init__()
        self.layer = layer

    def forward(self, state, **kwargs):
        resident = {name: tensor.to(state.device) for name, tensor in self.layer.named_parameters()}
        resident.update((name, tensor.to(state.device)) for name, tensor in self.layer.named_buffers())
        return torch.func.functional_call(self.layer, resident, (state,), kwargs)


def prepare_streamed_model(model):
    if model.model_version != "ESM-1b":
        raise ValueError("CUDA layer streaming is implemented for ESM1b only")
    if not torch.cuda.is_available():
        raise RuntimeError("CUDA layer streaming was requested but CUDA is not visible")
    free, total = torch.cuda.mem_get_info()
    if free < MIN_FREE_MIB * 1024 ** 2:
        raise RuntimeError(f"CUDA layer streaming needs {MIN_FREE_MIB} MiB free on this GPU")
    torch.cuda.set_per_process_memory_fraction(PROCESS_CAP_MIB * 1024 ** 2 / total)
    torch.set_float32_matmul_precision("highest")
    for name, child in model.named_children():
        if name != "layers":
            child.cuda()
    for index, layer in enumerate(model.layers):
        model.layers[index] = StreamedLayer(layer)
    return model
