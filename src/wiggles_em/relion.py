"""Reading RELION's 3D-classification populations — the occupancy everybody already has.

Every RELION 3D-classification job reports how its particles divided between
classes, and every paper built on one quotes those fractions. It is by far the
most widely available state population in cryo-EM, and it is the one Evans *et
al.* show to be **biased**: it counts per-image assignments, which requires
already knowing the distribution being measured.

That is the reason to read it rather than a reason not to. A number nobody
labels gets used as though it were a measurement, so this module produces a
:class:`~wiggles_em.populations.Populations` carrying
:attr:`~wiggles_em.populations.WeightSource.THREE_D_CLASSIFICATION`, whose
``banner()`` already says what that means and what would turn these fractions
into numbers. Nothing here computes a population; RELION did that. What is added
is the label.

**Where the number lives.** RELION writes one row per class in the
``data_model_classes`` block of a ``*_model.star`` file — the per-iteration one,
``run_it025_model.star`` — under ``_rlnClassDistribution``. The file is text, so
this needs no dependency and raises no pickle question.

**The trap this module exists to refuse.** A **2-D** classification job writes
the same block, with the same field, holding fractions that look identical and
mean something else entirely: how particles divided between 2-D class averages,
which is a statement about views and image quality, not about conformational
states. Read as state occupancy it would be a category error that looks
completely normal. ``data_model_general`` states
``_rlnReferenceDimensionality``, and this module refuses anything but 3 —
including a file that does not say, because the whole problem is that the two are
indistinguishable downstream.

**Two senses of occupancy, kept apart.** These are *state populations*: what
fraction of the particles occupied each conformation. They are not the per-atom
``occupancy`` column of a model file, which is what
:mod:`wiggles_em.occupancy` and :mod:`wiggles_em.composition` deal with. The
report says which sense it means, because a readout that just says "occupancy"
invites the wrong reading — see the compendium entry `occupancy-two-senses`.

**Refs.**

- Evans L, Dingeldein L, Covino R, Gilles MA, Thiede E, Cossio P. *Counting
  particles could give wrong probabilities in cryo-electron microscopy.*
  bioRxiv 2025.03.27.644168. **Preprint.** The bias, and why the label is not
  optional.
- RELION documentation, "Analyse results": the distribution of images over
  classes is in the ``data_model_classes`` table of the ``_model.star`` files.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from wiggles_em.populations import NEGLIGIBLE_WEIGHT, Populations, WeightSource

#: The block holding one row per class.
#:
#: Matched by **exact** name. RELION also writes ``data_model_class_1``,
#: ``data_model_class_2`` … blocks holding per-class resolution tables, and a
#: prefix or substring match would pick one of those up instead — a table with
#: no class distribution in it at all.
CLASSES_BLOCK = "model_classes"

#: The block of scalar metadata, carrying the one field that separates a 2-D
#: classification from a 3-D one.
GENERAL_BLOCK = "model_general"

#: The population of each class, as a fraction of the particle set.
DISTRIBUTION_FIELD = "_rlnClassDistribution"

#: The map each row describes. Optional in principle; without it the weights
#: cannot be mapped back to a volume on disk, which the report says.
REFERENCE_FIELD = "_rlnReferenceImage"

#: 2 for a 2-D classification, 3 for a 3-D one. See the module docstring.
DIMENSIONALITY_FIELD = "_rlnReferenceDimensionality"

#: How many classes RELION says the run had. Cross-checked against the rows
#: actually read: a short table would otherwise renormalise the classes it did
#: find, which is the failure the per-row length check already refuses.
N_CLASSES_FIELD = "_rlnNrClasses"

#: The ``#2`` a loop header may append to a column name.
_COLUMN_INDEX = re.compile(r"#\d+$")

#: STAR tokens: single-quoted, double-quoted, or bare. Quoting matters because a
#: reference image path may contain a space, and splitting on whitespace alone
#: would turn one filename into two columns and shift every field after it.
_TOKEN = re.compile(r"'([^']*)'|\"([^\"]*)\"|(\S+)")


def _tokenise(line: str) -> list[str]:
    """Whitespace-separated STAR tokens, honouring both quote styles."""
    return [next(g for g in m.groups() if g is not None) for m in _TOKEN.finditer(line)]


@dataclass
class _Block:
    """One ``data_`` block: its key/value pairs and its loop, if it has one."""

    name: str
    pairs: dict[str, str] = field(default_factory=dict)
    columns: tuple[str, ...] = ()
    rows: tuple[tuple[str, ...], ...] = ()


def read_blocks(text: str) -> dict[str, _Block]:
    """Parse a STAR file into blocks, by name with the ``data_`` prefix stripped.

    Deliberately minimal: enough for RELION's ``_model.star`` and no more. It
    handles ``loop_`` tables, ``_field value`` pairs, comments and quoting, and
    knows nothing about save frames or multi-line semicolon values, which RELION
    does not write here.
    """
    blocks: dict[str, _Block] = {}
    current: _Block | None = None
    columns: list[str] = []
    rows: list[tuple[str, ...]] = []
    in_loop_header = False
    seen_loop = False

    def flush() -> None:
        if current is not None:
            current.columns = tuple(columns)
            current.rows = tuple(rows)
            blocks[current.name] = current

    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("data_"):
            flush()
            name = line[len("data_") :]
            if name in blocks:
                # Silently keeping the last would be the loose-block-match error
                # in another costume: for a reader whose job is refusing to read
                # the wrong table, choosing one of two without saying is the same
                # class of mistake.
                raise ValueError(
                    f"data_{name} appears more than once. Which table holds the "
                    f"real values is not something this reader will decide for "
                    f"you — a RELION model file has one of each."
                )
            current = _Block(name=name)
            columns, rows, in_loop_header, seen_loop = [], [], False, False
            continue
        if current is None:
            continue
        if line == "loop_":
            if seen_loop:
                # A second loop_ used to append its columns to the first loop's
                # list, after which every row failed the length check with a
                # message blaming the row.
                raise ValueError(
                    f"data_{current.name} contains more than one loop_. This "
                    f"reader handles one table per block, and merging them would "
                    f"line rows up against the wrong columns."
                )
            in_loop_header, seen_loop = True, True
            continue
        tokens = _tokenise(line)
        if line.startswith("_"):
            if in_loop_header:
                # Position in the loop header is what fixes the column order; a
                # `#3` suffix is a comment on it. Stripped rather than left to the
                # tokeniser, which only separates it when a space precedes it —
                # so `_rlnClassDistribution#2` used to become the column *name*
                # and the file was refused as carrying no populations.
                columns.append(_COLUMN_INDEX.sub("", tokens[0]))
            elif len(tokens) >= 2:
                current.pairs[tokens[0]] = tokens[1]
            continue
        in_loop_header = False
        rows.append(tuple(tokens))
    flush()
    return blocks


@dataclass(frozen=True)
class Classification:
    """The populations of a 3-D classification, with the maps they belong to."""

    path: Path
    populations: Populations
    references: tuple[str, ...] = ()
    """The map each weight describes, parallel to
    ``populations.probabilities``. Empty when the file carried no
    ``_rlnReferenceImage`` column, which the report states rather than passing
    over: without it a weight cannot be traced to a volume.

    Either empty or exactly as long as the weights — enforced in
    ``__post_init__`` rather than coped with when reporting. The report used to
    carry a "N reference image(s) for M class(es)" branch that
    :func:`read_class_distribution` could never reach, since it appends one
    reference per row inside the loop that raises on a row of the wrong length.
    A guard against a shape that cannot occur reads as protection and is not."""

    def __post_init__(self) -> None:
        if self.references and len(self.references) != self.populations.n_states:
            raise ValueError(
                f"{len(self.references)} reference image(s) for "
                f"{self.populations.n_states} class(es). These must be parallel or a "
                f"weight is reported against the wrong map."
            )

    @property
    def n_classes(self) -> int:
        return self.populations.n_states

    @property
    def ranking(self) -> tuple[int, ...]:
        """Class indices, most populated first, ties broken by index.

        A *view* of the order, not the order itself. ``probabilities`` stays in
        file order so that index *i* is RELION's class *i+1* and
        ``relative_free_energy(reference=i)`` refers to the class the user
        thinks it does. Sorting the weights themselves would silently repoint
        every index at a different map.
        """
        p = self.populations.probabilities
        return tuple(sorted(range(len(p)), key=lambda i: (-p[i], i)))

    def report(self) -> str:
        lines = [
            f"3D classification populations from {self.path}",
            "",
            f"  {self.n_classes} class(es), ranked by population:",
        ]
        negligible = False
        for i in self.ranking:
            p = self.populations.probabilities[i]
            name = self.references[i] if i < len(self.references) else ""
            suffix = f"  {name}" if name else ""
            if p < NEGLIGIBLE_WEIGHT:
                # "0.00%" is the numeric spelling of "this state does not occur",
                # which is the claim invariant I3 exists to forbid. A class RELION
                # gave essentially nothing is a class it could not populate — not
                # evidence the conformation is absent.
                negligible = True
                lines.append(f"    class {i + 1:<4} < 0.01%{suffix}")
            else:
                lines.append(f"    class {i + 1:<4} {p * 100:6.2f}%{suffix}")

        if negligible:
            lines += [
                "",
                "  One or more classes hold too little of the data to report as a",
                "  fraction. That is a limit on what this run resolved, not a finding",
                "  that those conformations do not occur — a class the refinement could",
                "  not populate and a state the sample does not contain look identical",
                "  here.",
            ]

        if not self.references:
            lines += [
                "",
                "  No _rlnReferenceImage column, so these weights cannot be traced to",
                "  the maps they describe. The fractions are still RELION's; only the",
                "  mapping back to a volume is missing.",
            ]

        lines += [
            "",
            "  These are STATE POPULATIONS — what fraction of the particles occupied",
            "  each conformation. They are not the per-atom occupancy column of a model",
            "  file, which is a different quantity with the same name.",
            "",
            self.populations.banner(),
        ]
        return "\n".join(lines)


def _exact_int(value: object, what: str) -> int:
    """An exact integer, or a refusal naming what actually arrived.

    ``int(float(value))`` was wrong twice over and both ways mattered, because
    the value it parses is the 2-D guard's whole input. It **rounded 3.7 into 3**,
    admitting a garbage value through a check the module describes as impossible
    to talk out of; and ``float("inf")`` raises ``OverflowError``, which is not a
    ``ValueError`` and so escaped the documented contract.

    Strings are accepted because a JSON or MCP tool call delivers ``"3"``, and
    refusing that would make the argument work for one spelling of a number and
    not another. ``bool`` is refused: ``True == 1`` would make it a dimensionality.
    """
    if isinstance(value, bool):
        raise ValueError(f"{what} is {value!r}, which is a boolean, not a dimensionality")
    if isinstance(value, int):
        return value
    if isinstance(value, float | str):
        try:
            as_float = float(value)
        except (TypeError, ValueError):
            raise ValueError(
                f"{what} is {value!r}, which is not a number. It decides whether these "
                f"are conformational states or 2-D class averages, so it cannot be "
                f"skipped or guessed."
            ) from None
        if not math.isfinite(as_float) or as_float != int(as_float):
            raise ValueError(
                f"{what} is {value!r}, which is not a whole number. Rounding it would "
                f"admit a garbage value through the check that decides whether these "
                f"are conformational states at all."
            )
        return int(as_float)
    raise ValueError(f"{what} is {value!r} ({type(value).__name__}), which is not a number")


def _dimensionality(blocks: dict[str, _Block], declared: object, path: Path) -> int:
    """The reference dimensionality, from the file if it says and the caller if not.

    The file wins when it speaks. A ``declared`` value that contradicts it is an
    error rather than an override: it means the caller is pointing at a
    different file than they think, and quietly believing them would produce
    exactly the category error this module exists to refuse.
    """
    general = blocks.get(GENERAL_BLOCK)
    raw = general.pairs.get(DIMENSIONALITY_FIELD) if general is not None else None

    stated = _exact_int(raw, f"{path}: {DIMENSIONALITY_FIELD}") if raw is not None else None
    declared = _exact_int(declared, "dimensionality=") if declared is not None else None

    if stated is not None and declared is not None and stated != declared:
        raise ValueError(
            f"{path} states {DIMENSIONALITY_FIELD} = {stated} and dimensionality={declared} "
            f"was passed. The file wins, and the disagreement usually means this is not the "
            f"job you meant to read. Drop the argument to use the file's own value."
        )
    if stated is not None:
        resolved = stated
    elif declared is not None:
        resolved = declared
    else:
        raise ValueError(
            f"{path} does not state {DIMENSIONALITY_FIELD}, so whether these are "
            f"conformational states or 2-D class averages cannot be determined — and the "
            f"two are indistinguishable once the fractions are read. Pass "
            f"dimensionality=3 if you know this is a 3-D classification."
        )

    if resolved == 2:
        raise ValueError(
            f"{path} is a 2-D classification. Its class distribution is a statement "
            f"about 2-D class averages — how particles divided between views and image "
            f"qualities — not about conformational states, and reading it as state "
            f"occupancy would look entirely normal while meaning something else. Use "
            f"the _model.star of a 3-D classification job."
        )
    if resolved != 3:
        # Derived from `resolved`, not hardcoded. This branch used to deliver the
        # 2-D message for any non-3 value, so a file stating 4 was told it was
        # about 2-D class averages.
        raise ValueError(
            f"{path} states a reference dimensionality of {resolved}, which is neither "
            f"2 nor 3. This reader only knows what a 3-D classification's populations "
            f"mean, and will not assume {resolved} is a spelling of 3."
        )
    return resolved


def read_class_distribution(
    path: str | Path,
    *,
    dimensionality: int | None = None,
    temperature_k: float | None = None,
) -> Classification:
    """Read the class populations of a RELION 3-D classification.

    Args:
        path: A RELION ``*_model.star`` — the per-iteration one, e.g.
            ``run_it025_model.star``.
        dimensionality: Consulted **only** when the file does not state
            ``_rlnReferenceDimensionality``. Pass 3 to assert that a silent file
            is a 3-D classification. A value contradicting the file is refused.
        temperature_k: Pre-vitrification equilibrium temperature, passed through
            to :class:`~wiggles_em.populations.Populations`. Needed only for free
            energies, never defaulted, and **not** the temperature of the grid.

    Returns:
        A :class:`Classification`: the populations labelled
        ``THREE_D_CLASSIFICATION``, and the map each one describes.

    Raises:
        ValueError: not a ``_model.star``, a 2-D classification, no
            dimensionality to check, no ``_rlnClassDistribution`` column, a
            malformed row, or weights :meth:`Populations.declare` rejects.
        FileNotFoundError: no such file.
    """
    path = Path(path)
    blocks = read_blocks(path.read_text(errors="replace"))

    classes = blocks.get(CLASSES_BLOCK)
    if classes is None:
        found = ", ".join(sorted(blocks)) or "none"
        raise ValueError(
            f"{path} has no data_{CLASSES_BLOCK} block, so it is not a RELION model "
            f"file. Blocks found: {found}. The file wanted is the per-iteration "
            f"_model.star of a classification job, e.g. run_it025_model.star."
        )

    _dimensionality(blocks, dimensionality, path)

    if DISTRIBUTION_FIELD not in classes.columns:
        found = ", ".join(classes.columns) or "none"
        raise ValueError(
            f"{path}: data_{CLASSES_BLOCK} has no {DISTRIBUTION_FIELD} column, so it "
            f"carries no populations. Columns found: {found}."
        )
    where = classes.columns.index(DISTRIBUTION_FIELD)
    ref_at = classes.columns.index(REFERENCE_FIELD) if REFERENCE_FIELD in classes.columns else None

    weights: list[float] = []
    references: list[str] = []
    for n, row in enumerate(classes.rows, start=1):
        if len(row) != len(classes.columns):
            raise ValueError(
                f"{path}: class row {n} has {len(row)} value(s) for "
                f"{len(classes.columns)} column(s). Skipping it would drop a class and "
                f"renormalise the rest, changing every population reported."
            )
        try:
            weights.append(float(row[where]))
        except ValueError:
            raise ValueError(
                f"{path}: class row {n} has {row[where]!r} in {DISTRIBUTION_FIELD}, "
                f"which is not a number."
            ) from None
        if ref_at is not None:
            references.append(row[ref_at])

    if not weights:
        raise ValueError(
            f"{path}: data_{CLASSES_BLOCK} has no rows. A classification with no classes "
            f"is not a distribution over anything."
        )

    # RELION already wrote down how many classes the run had, and it is the
    # cheapest possible guard against the very thing the per-row length check
    # refuses: a short table renormalises the classes it *did* find, so two rows
    # of 0.3 come back as 50/50 with a class silently gone. This value was being
    # parsed and discarded.
    general = blocks.get(GENERAL_BLOCK)
    stated_n = general.pairs.get(N_CLASSES_FIELD) if general is not None else None
    if stated_n is not None:
        expected = _exact_int(stated_n, f"{path}: {N_CLASSES_FIELD}")
        if expected != len(weights):
            raise ValueError(
                f"{path} states {N_CLASSES_FIELD} = {expected} but data_{CLASSES_BLOCK} "
                f"has {len(weights)} row(s). Normalising over the rows that are present "
                f"would promote every one of them to cover for the missing class, and "
                f"every population reported would be wrong by a factor nobody can see."
            )

    return Classification(
        path=path,
        populations=Populations.declare(
            weights,
            WeightSource.THREE_D_CLASSIFICATION,
            temperature_k=temperature_k,
        ),
        references=tuple(references),
    )
