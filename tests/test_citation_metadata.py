"""Metadata release checks; use only the standard library in public CI."""
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[1]

def test_citation_creators_version_and_separate_studio_doi():
    p=ROOT/'CITATION.cff'
    assert p.is_file()
    s=p.read_text(encoding='utf-8')
    assert 'cff-version: "1.2.0"' in s
    assert 'version: "1.0.0"' in s
    assert 'license: MIT' in s
    assert 'https://github.com/sb2cl/biosensor-scientific-reports-repro' in s
    expected=[('Andrés','Arboleda-García'),('Yadira','Boada'),('Jesús','Picó'),('Alejandro','Vignoni')]
    actual=re.findall(r'^  - given-names: "([^"]+)"\n    family-names: "([^"]+)"',s,re.MULTILINE)
    assert actual==expected
    assert '0000-0001-5677-2702' in s and '0000-0001-9977-7132' in s
    assert not re.search(r'^doi:',s,re.MULTILINE)
    assert '10.5281/zenodo.23461067' not in s
    lic=(ROOT/'LICENSE').read_text(encoding='utf-8')
    assert 'Copyright (c) 2026 Universitat Politècnica de València' in lic
    assert 'MIT License' in lic
