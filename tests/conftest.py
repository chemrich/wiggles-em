"""Shared test fixtures and the two ways a view gets exercised."""

from __future__ import annotations

import pytest

from wiggles_em.atoms import Atom
from wiggles_em.backends.fake import FakeBackend
from wiggles_em.backends.pymol import PymolBackend
from wiggles_em.bfactors import clear_stash
from wiggles_em.port import FakePort
from wiggles_em.provenance import forget


@pytest.fixture(autouse=True)
def _isolate_module_state():
    """Both the B-factor stash and the provenance registry are module-level.

    Without this, a view in one test leaves state that changes what another
    test sees — the sort of coupling that makes a suite pass in one order and
    fail in another. Provenance especially: a leaked declaration would make
    "UNKNOWN by default" pass for the wrong reason.
    """
    clear_stash()
    forget()
    yield
    clear_stash()
    forget()


#: ``.npy`` descriptors :func:`write_npy` can pack a body for. A descriptor
#: outside this map writes a header and no body, which is all the object-array
#: and unsupported-layout tests need — the reader refuses before reading a byte
#: of it.
_NPY_PACK = {"<f8": "d", "<f4": "f", "<i4": "i", "<i8": "q"}


def write_npy(path, values=(), *, descr="<f8", shape=None, truncate_body=False):
    """A minimal ``.npy``, laid out the way numpy lays one out.

    One implementation, because `wiggles_em.npy` is the only parser of this format
    in the package and hand-rolled copies of the header arithmetic are how a
    fixture ends up subtly different from the file it is meant to imitate.

    **The padding is the part that was wrong.** numpy pads the header so that
    ``len(magic + version + header_len + header)`` is a multiple of 64, which puts
    the array data on a 64-byte boundary — and the trailing newline counts inside
    that. This helper used to align the header *before* adding the newline, so
    every fixture came out one byte off and a reader that located the body by
    rounding up to the next 64-byte boundary — a legitimate reading of the spec —
    would have passed the whole suite and failed on every real file.

    ``shape`` defaults to 1-D over ``values``; pass it to write a grid, whose
    refusal is the point of several tests, and note numpy's 1-D trailing comma
    (``(3,)`` not ``(3)``). A structured ``descr`` is a list of ``(name, format)``
    **tuples**, which is what numpy writes and what makes a cryoSPARC ``.cs``
    unreadable as a plain table. ``truncate_body`` writes a header promising more
    values than follow it, for the truncation refusals.
    """
    import struct

    shape = shape if shape is not None else (len(values),)
    fmt = _NPY_PACK.get(descr) if isinstance(descr, str) else None
    count = 1
    for dim in shape:
        count *= dim
    if fmt and not truncate_body and values and count != len(values):
        raise AssertionError(
            f"write_npy: shape {shape} promises {count} value(s) but {len(values)} were "
            f"given. A header that disagrees with its body is a real failure mode, but "
            f"it has to be asked for with truncate_body=True, not stumbled into."
        )

    if isinstance(descr, list):
        rendered = "[" + ", ".join(f"('{n}', '{f}')" for n, f in descr) + "]"
    else:
        rendered = f"'{descr}'"
    header = f"{{'descr': {rendered}, 'fortran_order': False, 'shape': ({dims_of(shape)}), }}"
    # +1 for the newline that closes the header: it is inside the aligned length.
    header += " " * ((-(10 + len(header) + 1)) % 64) + "\n"

    # A structured descriptor cannot index the pack table (it is a list, and
    # unhashable) and needs no body: every reader refuses it on the header alone.
    body = struct.pack(f"<{len(values)}{fmt}", *values) if fmt and values else b""
    path.write_bytes(
        b"\x93NUMPY\x01\x00" + struct.pack("<H", len(header)) + header.encode("latin1") + body
    )
    return path


def dims_of(shape) -> str:
    """numpy's shape rendering, including the 1-D trailing comma."""
    return ", ".join(str(d) for d in shape) + ("," if len(shape) == 1 else "")


def atom_rows(rows) -> list[tuple]:
    """Pad ``(chain, resi, resn, name, alt, q, b)`` rows out to ATOM_EXPR.

    Atom identity is ``(model, rank)`` — chain/residue/name/altloc collide on
    insertion codes and across a selection spanning two models, and ``index``
    is renumbered whenever atoms are removed. Most tests do not care which
    model an atom is in, so they write seven fields and get a distinct rank
    each; a test *about* identity writes all nine itself.
    """
    return [row if len(row) == 9 else (*row, "m", i) for i, row in enumerate(rows, start=1)]


def make_atoms(rows) -> list[Atom]:
    """Build atoms from seven- or nine-field rows."""
    return [
        Atom(chain=c, resi=i, resn=n, name=a, alt=alt, q=q, b=b, model=model, rank=rank)
        for c, i, n, a, alt, q, b, model, rank in atom_rows(rows)
    ]


def iterate_response(rows) -> dict:
    """The port response a backend gets when it reads atoms back."""
    return {"iterate_to_list": atom_rows(rows)}


class Drawn:
    """The result of a view, plus what each backend made of it.

    Views return ``(report, Scene)`` and draw nothing themselves, so a test has
    two distinct things it can assert on and they answer different questions:

    - ``scene`` / ``ops`` — what the view *decided*. Invariants belong here.
      A claim about what is drawn is a claim about this value, and it cannot
      pass because of a substring that happened to match.
    - ``port`` — what PyMOL would actually receive. Regression tests belong
      here: they are what stops the seam from changing the picture.
    """

    def __init__(self, report: str, scene, port: FakePort, pymol: PymolBackend, fake: FakeBackend):
        self.report = report
        self.scene = scene
        self.port = port
        self.pymol = pymol
        self.fake = fake

    @property
    def ops(self):
        return list(self.scene)

    @property
    def notes(self) -> str:
        return "\n".join(self.pymol.notes)

    @property
    def full_report(self) -> str:
        """Report plus backend caveats — what a host would actually print."""
        return self.report + ("\n" + self.notes if self.notes else "")

    def ran(self, needle: str) -> bool:
        return self.port.ran(needle) or any(
            needle in str(a) or any(needle in str(x) for x in args)
            for a, args, _ in self.port.queries
        )


def render(result, rows=(), *, port=None, preserve_bfactors: bool = True, normalised=None) -> Drawn:
    """Render an already-computed ``(report, scene)`` through both backends.

    Rendering through *both* is deliberate. ``FakeBackend`` is strict about ops
    no viewer may honour, so a view that emitted a forbidden op fails here even
    if the PyMOL lowering happened to swallow it.
    """
    report, scene = result

    fake = FakeBackend()
    fake.render(scene)

    if port is None:
        port = FakePort(iterate_response(rows))
    pymol = PymolBackend(port, preserve_bfactors=preserve_bfactors, normalised=normalised)
    pymol.render(scene)

    return Drawn(report, scene, port, pymol, fake)


def draw(
    view, rows, *args, preserve_bfactors: bool = True, port=None, normalised=None, **kwargs
) -> Drawn:
    """Run an atoms-first view over ``rows`` and render what it returned."""
    return render(
        view(make_atoms(rows), *args, **kwargs),
        rows,
        port=port,
        preserve_bfactors=preserve_bfactors,
        normalised=normalised,
    )
