"""Reading a weight vector off disk, whatever produced it.

**A weight vector is the same list of floats however it was computed.** A
deconvolved density integrated over its basins, an ensemble reweighted against
the image stack, and a tally of 3D-class assignments all arrive here as *n*
numbers, one per state. Nothing in the file distinguishes them — which is the
whole reason :class:`~wiggles_em.populations.WeightSource` exists, and the
reason this reader takes it as an argument rather than trying to work it out.

So the generic reader is the honest shape, and the method-specific ones are thin
doors onto it that supply the label:
:func:`~wiggles_em.recovar.read_deconvolved_weights` asserts RECOVAR's
deconvolution, and :func:`~wiggles_em.relion.read_class_distribution` reads
RELION's own table and asserts classification.

**The default is UNKNOWN**, matching
:meth:`~wiggles_em.populations.Populations.declare`. A caller who does not say
gets weights whose banner reads "NOT DECLARED … treat them as unusable for any
quantitative claim until the method is known", which is the correct answer to a
file that arrived with no provenance.

**What is read, and what is refused.** A 1-D ``.npy`` or a text file of one
weight per line. Anything multidimensional is refused rather than flattened:
reducing a grid or a likelihood matrix to per-state weights is a modelling
decision, and making it silently would turn somebody's density grid into a
confident-looking distribution. ``.npy`` files holding Python objects are refused
too, because reading them means unpickling and unpickling runs whatever code the
file contains — the position :mod:`wiggles_em.heterogeneity` and
:mod:`wiggles_em.recovar` already take.
"""

from __future__ import annotations

import re
from pathlib import Path

from wiggles_em import npy
from wiggles_em.populations import Populations, WeightSource


def read_float_rows(text: str, *, source: str | Path = "input") -> list[list[float]]:
    """Rows of floats from a ``np.savetxt``-style file.

    Blank lines and ``#`` comments are dropped. Separators may be whitespace,
    tabs or commas.

    **A non-numeric line is a header only before the first numeric row.** After
    data has started it is a defect and raises, because the alternative is what
    this function used to do: drop the line and carry on, so a file reading
    ``0.6 / 0.4 / N/A`` came back as two states summing to exactly 1.0 with the
    third silently gone and the survivors renormalised to cover for it.
    :func:`~wiggles_em.relion.read_class_distribution` refuses that case by name
    — "skipping it would drop a class and renormalise the rest, changing every
    population reported" — and this path did the opposite on identical input.

    Raises:
        ValueError: a line after the first numeric row does not parse as numbers.
    """
    rows: list[list[float]] = []
    for n, line in enumerate(text.splitlines(), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        try:
            rows.append([float(part) for part in re.split(r"[,\t ]+", stripped)])
        except ValueError:
            if rows:
                raise ValueError(
                    f"{source}: line {n} does not parse as numbers ({stripped!r}), and "
                    f"{len(rows)} row(s) of data came before it — so it is corruption "
                    f"rather than a header. Dropping it would remove a value and "
                    f"renormalise every other one, changing every number reported."
                ) from None
            continue  # a leading header line
    return rows


def read_npy_1d(path: Path, *, multidimensional_hint: str = "") -> list[float]:
    """A 1-D ``.npy`` of numbers, via the shared parser in :mod:`wiggles_em.npy`.

    Narrower than :func:`~wiggles_em.heterogeneity.read_latent_table`'s 2-D use of
    the same parser, on purpose: a weight vector is one-dimensional, and
    accepting a 2-D array here would quietly flatten a grid into a list of
    weights.

    ``multidimensional_hint`` is appended to the not-one-dimensional refusal.
    It is passed rather than inferred because *what* a caller's multidimensional
    array probably is depends on the method: for RECOVAR it is the density grid
    and the missing step is basin integration, and this reader has no business
    knowing that.

    Raises:
        ValueError: anything :func:`wiggles_em.npy.read_header` refuses, or a
            shape that is not one-dimensional.
    """
    header = npy.read_header(path)
    if header.ndim != 1:
        raise ValueError(
            f"{path} has shape {header.shape}, but a weight vector is one-dimensional "
            f"— one weight per state. A multidimensional array is a grid or a matrix, "
            f"and reducing it to weights is a modelling decision this reader will not "
            f"make on your behalf.{multidimensional_hint}"
        )
    return npy.read_values(header)


def read_weights(
    path: str | Path,
    source: WeightSource = WeightSource.UNKNOWN,
    *,
    uncertainty: list[float] | None = None,
    temperature_k: float | None = None,
    multidimensional_hint: str = "",
) -> Populations:
    """Read per-state weights and label them with a declared source.

    Args:
        path: A 1-D ``.npy``, or a text file of one weight per line.
        source: How these weights were computed. **The caller is asserting
            this**, exactly as :mod:`wiggles_em.provenance` has callers assert
            how a volume was made. Nothing here inspects the values to decide;
            a flat histogram and a deconvolved density are the same list of
            floats. The default of ``UNKNOWN`` is the honest answer for a file
            that came with no provenance, and its banner says so.
        uncertainty: One standard deviation per weight, on the same scale as the
            weights themselves. Optional; its absence is stated rather than
            filled in.
        temperature_k: Pre-vitrification equilibrium temperature, needed only for
            free energies and never defaulted. **Not** the temperature of the
            grid.
        multidimensional_hint: Appended to the refusal raised when the file is
            not one-dimensional, so a method-specific door can say what the
            caller's array probably is and what step is missing.

    Returns:
        A :class:`~wiggles_em.populations.Populations`, normalised, carrying the
        declared source.

    Raises:
        ValueError: unreadable, empty, not one-dimensional, or weights
            :meth:`Populations.declare` rejects.
        FileNotFoundError: no such file.
    """
    path = Path(path)
    # Dispatch on the file's own magic, not its suffix. A cryoSPARC `.cs` file is
    # a ``.npy`` under another name, and suffix dispatch sent it down the text
    # path to be refused as "no weights found" — true, useless, and it hid the
    # structured-array refusal that would have told the caller what to do.
    with path.open("rb") as handle:
        is_npy = handle.read(6) == b"\x93NUMPY"
    if path.suffix == ".npy" and not is_npy:
        raise ValueError(
            f"{path} is named .npy but is not a .npy file — it does not start with "
            f"the format's magic bytes. The name and the contents disagree, which is "
            f"worth knowing about rather than working around by reading it as text."
        )
    if is_npy:
        values = read_npy_1d(path, multidimensional_hint=multidimensional_hint)
    else:
        rows = read_float_rows(path.read_text(errors="replace"), source=path)
        if any(len(r) > 1 for r in rows):
            raise ValueError(
                f"{path} has more than one value per line. A weight vector is one "
                f"weight per state; a grid or a matrix needs reducing to per-state "
                f"weights first, and this reader will not choose how."
                f"{multidimensional_hint}"
            )
        values = [r[0] for r in rows]
    if not values:
        raise ValueError(f"{path}: no weights found")
    return Populations.declare(
        values,
        source,
        uncertainty=uncertainty,
        temperature_k=temperature_k,
    )
