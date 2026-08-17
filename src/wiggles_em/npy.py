"""Reading NumPy's ``.npy`` format, without numpy and without unpickling.

**One parser.** This module exists because there were two — a 1-D one for weight
vectors and a 2-D one for latent tables — and every defect in the format handling
had to be fixed in both copies or in neither. That is the trap
:mod:`wiggles_em.provenance`'s history already paid for twice across two
repositories, reproduced inside one.

The format is specified and simple: the magic string ``\\x93NUMPY``, a version,
a header length, a Python-literal header dict, then raw little-endian values.
Only the *header* is needed to decide whether a file can be read at all, which
matters: a cryoSPARC ``.cs`` particle set is routinely gigabytes, and it is
refused on its header. Nothing here reads a body it has not first agreed to.

**Everything raises :class:`ValueError`.** ``struct`` raises ``struct.error`` on a
truncated buffer, which is **not** a ``ValueError`` subclass — so a half-written
file used to escape past callers that documented ``ValueError`` and past
:func:`~wiggles_em.heterogeneity.read_latent_table`'s report-don't-raise contract,
surfacing as a traceback about buffer sizes. Truncation is an ordinary thing to
find on disk during an rsync or an interrupted export, and it is reported as
such.

**Object arrays are refused rather than unpickled**, because reading one executes
whatever is inside it and a job directory is often somebody else's. A
*structured* array is a separate case and gets its own message: it holds named
columns and needs one chosen, which is not a security decision and must not be
described as one.
"""

from __future__ import annotations

import ast
import struct
from dataclasses import dataclass
from pathlib import Path

#: Little-endian dtype descriptors this reader understands, mapped to ``struct``
#: codes. Anything else is refused **by name** rather than guessed at.
DTYPES = {"<f4": "f", "<f8": "d", "<i4": "i", "<i8": "q"}

#: How much of a file to read to be sure of holding the whole header. The format
#: allows 64 KiB in version 1 and 4 GiB in version 2+, but a real header is a
#: few hundred bytes; this is read first and extended only if the declared length
#: exceeds it. The point is never to pull a multi-gigabyte particle file into
#: memory in order to reject it.
HEAD_BYTES = 8192

MAGIC = b"\x93NUMPY"


@dataclass(frozen=True)
class Header:
    """A parsed ``.npy`` header, and where the values start."""

    path: Path
    descr: str
    """A dtype string. A structured or object descriptor never reaches here —
    :func:`read_header` refuses both, with different messages."""

    shape: tuple[int, ...]
    body_offset: int

    @property
    def count(self) -> int:
        """How many values the header says the body holds."""
        n = 1
        for dim in self.shape:
            n *= dim
        return n

    @property
    def ndim(self) -> int:
        return len(self.shape)


def field_names(descr: list, limit: int = 6) -> str:
    """The column names of a structured dtype, for a refusal that names them.

    Worth naming rather than counting: a caller who can see the columns can pick
    the one they meant, and a caller told only "structured array" cannot.
    """
    names = [f[0] for f in descr if isinstance(f, list | tuple) and f]
    shown = ", ".join(str(n) for n in names[:limit])
    return shown + (f", … {len(names) - limit} more" if len(names) > limit else "")


def _truncated(path: Path, what: str) -> ValueError:
    return ValueError(
        f"{path} is truncated: it ends in the middle of {what}. An interrupted "
        f"export or a copy still in progress looks exactly like this."
    )


def read_header(path: str | Path) -> Header:
    """Parse a ``.npy`` header, reading only as much of the file as that needs.

    Raises:
        ValueError: not a ``.npy``, truncated, an unreadable or malformed
            header, a structured or object dtype, an unsupported layout, or
            Fortran order.
        FileNotFoundError: no such file.
    """
    path = Path(path)
    with path.open("rb") as handle:
        head = handle.read(HEAD_BYTES)
        if head[:6] != MAGIC:
            raise ValueError(f"{path} is not a .npy file")
        if len(head) < 10:
            raise _truncated(path, "the version and header length")

        major = head[6]
        size = 2 if major == 1 else 4
        start = 8 + size
        if len(head) < start:
            raise _truncated(path, "the header length")
        (header_len,) = struct.unpack("<H" if major == 1 else "<I", head[8:start])

        if len(head) < start + header_len:
            # A legal but unusually large header. Read exactly the rest of it
            # rather than the rest of the file.
            handle.seek(start)
            raw_header = handle.read(header_len)
        else:
            raw_header = head[start : start + header_len]
    if len(raw_header) < header_len:
        raise _truncated(path, "the header")

    try:
        header = ast.literal_eval(raw_header.decode("latin1").strip())
    except (ValueError, SyntaxError) as exc:
        raise ValueError(f"{path}: unreadable header: {exc}") from None
    if not isinstance(header, dict):
        raise ValueError(f"{path}: header is {type(header).__name__}, not a dict")

    descr, shape = header.get("descr"), header.get("shape")

    if isinstance(descr, list):
        raise ValueError(
            f"{path} holds a structured array with named columns "
            f"({field_names(descr)}), not a plain numeric array — a cryoSPARC "
            f"`.cs` file is one of these. Extract the one column you mean to a "
            f"plain array first. Note also that cryoSPARC's newest `.cs` format "
            f"is not numpy-readable at all and needs cryosparc-tools to open, so "
            f"a file that fails even to parse may be that."
        )
    if isinstance(descr, str) and descr.startswith(("|O", "O")):
        raise ValueError(
            f"{path} holds Python objects, which can only be read by unpickling, "
            f"and unpickling runs whatever code the file contains"
        )
    if not isinstance(descr, str):
        # Distinct from the object-array case on purpose. Reporting a header with
        # no usable `descr` as a pickling hazard sends the reader after a
        # security problem that is not there — the same misdiagnosis structured
        # arrays used to get.
        raise ValueError(
            f"{path}: header has no usable 'descr' (got {descr!r}), so the value "
            f"type is unknown. The header is malformed rather than dangerous."
        )
    if header.get("fortran_order"):
        raise ValueError(f"{path}: Fortran-ordered arrays are not read")
    if descr not in DTYPES:
        raise ValueError(f"{path}: unsupported layout {descr!r}")
    if not isinstance(shape, tuple) or not all(isinstance(d, int) and d >= 0 for d in shape):
        raise ValueError(f"{path}: header shape {shape!r} is not a tuple of sizes")

    return Header(path=path, descr=descr, shape=shape, body_offset=start + header_len)


def read_values(header: Header) -> list[float]:
    """The body of an already-parsed header, flat and in C order.

    Raises:
        ValueError: the file holds fewer values than its header promises.
    """
    fmt = DTYPES[header.descr]
    width = struct.calcsize(fmt)
    wanted = header.count * width
    with header.path.open("rb") as handle:
        handle.seek(header.body_offset)
        body = handle.read(wanted)
    if len(body) < wanted:
        raise ValueError(
            f"{header.path} is truncated: its header promises {header.count} value(s) "
            f"of {header.descr} ({wanted} bytes) but only {len(body)} byte(s) follow "
            f"the header. Reading the values that are there would silently drop the "
            f"rest."
        )
    return [float(v) for v in struct.unpack(f"<{header.count}{fmt}", body)]
