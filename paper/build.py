"""Rebuild the searchable paper with fixed document properties."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import pymupdf

AUTHOR = "Cubic Trace Notes"
PAPERS = {
    "exact_rank_25": ("exact_rank_25", "An elliptic curve over Q of unconditional Mordell-Weil rank 25 and trivial 2-primary Tate-Shafarevich group"),
    "report": ("rank_bounds", "An unconditional upper bound of 74 for ICARM 4239"),
}


def main():
    source = Path(__file__).resolve().parent
    stem, = [name for name in PAPERS if (source / (name + ".tex")).is_file()]
    target, title = PAPERS[stem]
    with TemporaryDirectory() as temp:
        work = Path(temp)
        for file in source.iterdir():
            if file.suffix in (".tex", ".bib"):
                shutil.copyfile(file, work / file.name)
        env = dict(os.environ, SOURCE_DATE_EPOCH="946684800", TZ="UTC")
        subprocess.run(["tectonic", stem + ".tex"], cwd=work, env=env, check=True)
        with pymupdf.open(work / (stem + ".pdf")) as doc:
            doc.set_metadata({"title": title, "author": AUTHOR})
            doc.del_xml_metadata()
            catalog = doc.pdf_catalog()
            doc.xref_set_key(catalog, "OpenAction", "null")
            catalog_dictionary = doc.xref_object(catalog, compressed=False)
            doc.update_object(catalog, catalog_dictionary.replace("/OpenAction null", ""))
            info = int(doc.xref_get_key(-1, "Info")[1].split()[0])
            fields = "/Title " + pymupdf.get_pdf_str(title) + " /Author " + pymupdf.get_pdf_str(AUTHOR)
            doc.update_object(info, "<< " + fields + " >>")
            identifier = hashlib.sha256(title.encode()).hexdigest()[:32]
            doc.xref_set_key(-1, "ID", f"[<{identifier}><{identifier}>]")
            out = source / (target + ".pdf")
            doc.save(out, garbage=4, deflate=True, clean=True, no_new_id=True)
        with pymupdf.open(out) as audit:
            expected = {"title": title, "author": AUTHOR}
            actual = {k: v for k, v in audit.metadata.items() if k != "format" and v}
            if actual != expected or audit.embfile_count() or audit.get_xml_metadata():
                raise ValueError("Unexpected document properties or attachments")
            print(f"Rebuilt {out.name}, {len(audit)} searchable pages.")


if __name__ == "__main__":
    main()
