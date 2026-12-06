"""Thin wrapper around the EVO 2 foundation model (Arc Institute).

EVO 2 (evo2-7b / evo2-40b) is used for two capabilities:

  scoring     — model likelihood of a window and of its mutants. Drops in
                likelihood for lytic-gene-adjacent windows proxy regulatory
                importance; likelihood deltas under mutation proxy
                functional constraint.
  generation  — prompted multi-kb generation with controllable chromatin
                accessibility features, used in Phase 3 to propose
                repressive regulatory elements.

Hardware note: EVO 2 inference needs an NVIDIA GPU (bf16, flash-attn); the
7b model fits in ~24 GB VRAM. On machines without a GPU this client runs in
dry-run mode so the pipeline is still testable end to end.

Install:  pip install evo2  (see https://github.com/ArcInstitute/evo2)
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

DEFAULT_MODEL = "evo2_7b"


@dataclass
class Evo2Client:
    model_name: str = DEFAULT_MODEL
    device: str = "cuda"
    _model: object | None = field(default=None, init=False, repr=False)

    @property
    def available(self) -> bool:
        try:
            import evo2  # noqa: F401
            import torch
            return bool(torch.cuda.is_available())
        except ImportError:
            return False

    def load(self) -> None:
        if self._model is not None:
            return
        if not self.available:
            raise RuntimeError(
                "EVO 2 not available: install the `evo2` package and run on a "
                "CUDA GPU. Use dry_run=True to develop without one."
            )
        from evo2 import Evo2
        self._model = Evo2(self.model_name)

    # -- scoring ---------------------------------------------------------

    def score_sequence(self, sequence: str, layer: str | None = None) -> float:
        """Mean log-likelihood per base of `sequence` under the model."""
        self.load()
        scores = self._model.score_sequences([sequence])  # type: ignore[union-attr]
        return float(scores[0])

    def mutation_sensitivity(self, sequence: str, positions: Sequence[int],
                             alt_base: str = "N") -> list[float]:
        """Likelihood delta per mutated position — a constraint/conservation proxy."""
        self.load()
        base_ll = self.score_sequence(sequence)
        deltas = []
        for pos in positions:
            mutant = sequence[:pos] + alt_base + sequence[pos + 1:]
            deltas.append(base_ll - self.score_sequence(mutant))
        return deltas

    # -- generation ------------------------------------------------------

    def generate(self, prompt: str, n_tokens: int = 4096,
                 temperature: float = 1.0, top_k: int = 4) -> str:
        """Generate DNA continuing `prompt` (Phase 3 candidate elements)."""
        self.load()
        out = self._model.generate(  # type: ignore[union-attr]
            prompt_seqs=[prompt], n_tokens=n_tokens,
            temperature=temperature, top_k=top_k,
        )
        return out.seqs[0]


def diagnose() -> str:
    """Human-readable environment check with actionable guidance."""
    lines = []
    try:
        import torch
        cuda = torch.cuda.is_available()
        gpu = torch.cuda.get_device_name(0) if cuda else None
        vram = (torch.cuda.get_device_properties(0).total_memory / 2**30
                if cuda else 0)
        lines.append(f"torch {torch.__version__}: cuda={cuda}"
                     + (f" ({gpu}, {vram:.1f} GB)" if cuda else ""))
    except ImportError:
        lines.append("torch: NOT INSTALLED")
        cuda, vram = False, 0
    try:
        import evo2  # noqa: F401
        lines.append("evo2: installed")
        evo2_ok = True
    except ImportError:
        lines.append("evo2: NOT INSTALLED")
        evo2_ok = False

    if evo2_ok and cuda:
        if vram >= 24:
            lines.append("READY: evo2_7b fits.")
        elif vram >= 4:
            lines.append("READY (small): evo2_1b_base fits; evo2_7b needs "
                         ">=24 GB — use a cloud GPU for final scoring.")
        else:
            lines.append("GPU too small for any EVO 2 model; cloud GPU needed.")
    else:
        lines.append("NOT READY. On Windows run inside WSL2: "
                     "bash scripts/setup_evo2_wsl.sh (see docs/evo2_setup.md).")
    return "\n".join(lines)


class DryRunClient(Evo2Client):
    """Deterministic stand-in so the pipeline runs without a GPU.

    Returns length/GC-derived pseudo-scores; clearly labelled via method
    strings ('evo2-dryrun') so dry-run rows never masquerade as real results.
    """

    @property
    def available(self) -> bool:
        return True

    def load(self) -> None:
        self._model = "dryrun"

    def score_sequence(self, sequence: str, layer: str | None = None) -> float:
        seq = sequence.upper()
        gc = (seq.count("G") + seq.count("C")) / max(len(seq), 1)
        return -(1.0 + abs(gc - 0.5))  # plausible negative log-lik

    def generate(self, prompt: str, n_tokens: int = 4096,
                 temperature: float = 1.0, top_k: int = 4) -> str:
        return prompt + "N" * n_tokens


if __name__ == "__main__":
    print(diagnose())
