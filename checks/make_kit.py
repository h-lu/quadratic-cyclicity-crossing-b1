"""Package the sources and reproducibility files. Keep the PDF separate."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

sections = (
    "introduction", "return", "balance", "derivatives", "upper",
    "scale", "edge", "realization", "attainment-edge", "loss", "right",
)
checks = (
    "check_pdf.py", "make_kit.py", "identities.py", "edge_identities.py",
    "witness.md", "witness.py", "right-witness.md", "right_witness.py",
    "edge_values.py", "transition_bounds.py", "results.txt", "verification.md",
    "variation-bounds.md", "flow.py",
)
pdf = Path("output/pdf/crossing.pdf")
archive = Path("output/reproduction.zip")
sources = [
    Path("README.md"), Path("Makefile"), Path("requirements.txt"),
    Path("crossing.tex"), Path("abstract.tex"),
    Path("figures/transition.py"), Path("figures/parameters.tex"),
    *(Path("sections") / (name+".tex") for name in sections),
    *(Path("checks") / name for name in checks),
]


def digest(data, filename):
    return f"{sha256(data).hexdigest()}  {filename}\n"


def member(filename):
    info = ZipInfo(f"quadratic-cyclicity-crossing-b1-candidate/{filename}",
                   (2026, 12, 15, 0, 0, 0))
    info.create_system = 3
    info.compress_type = ZIP_DEFLATED
    info.external_attr = 0o100644 << 16
    return info


manifest = []
with ZipFile(archive, "w") as bundle:
    for path in sorted(sources):
        if path.is_symlink() or not path.resolve().is_relative_to(Path.cwd()):
            raise ValueError(f"Expected a regular local file: {path}")
        data = path.read_bytes()
        bundle.writestr(member(path.as_posix()), data)
        manifest.append(digest(data, path.as_posix()))
    checksums = "".join(manifest).encode("utf-8")
    bundle.writestr(member("SHA256SUMS"), checksums)

with ZipFile(archive) as bundle:
    if len(bundle.infolist()) != len(sources)+1 or bundle.testzip() is not None:
        raise ValueError("Invalid archive")
    for path in (*sources, Path("SHA256SUMS")):
        expected = checksums if path.name == "SHA256SUMS" else path.read_bytes()
        if bundle.read(member(path.as_posix()).filename) != expected:
            raise ValueError(f"Archive member differs from its source: {path}")

Path("SHA256SUMS").write_bytes(checksums)
Path("output/SHA256SUMS").write_text(
    "".join(digest(path.read_bytes(), path.as_posix()) for path in (pdf, archive))
)
print(f"{archive} contains {len(sources)} files and their SHA-256 checksums.")
