"""Verify NPY content from the reference archive, independent of ZIP compression."""
import hashlib
from zipfile import ZipFile

MEMBERS={
    "genes.npy":"1a5bd7ca70763308a8f59d71a5839ddb9668727aa61818318f18ba9c926d3379",
    "symbols.npy":"1c3cba695ed72486a74e1905835f4dc111897971124aab276f2b675a95bd12ac",
    "counts.npy":"b69c1e7037fa4c2cb71d9744e33722319bb7ca8325f122a50ffb44d98b3278eb",
    "groups.npy":"3e51e95b781f986b9a9d4fdc4a76cf0c6388ee61e656be17b7889463c6c1532b",
}

def verify(path):
    with ZipFile(path) as z:
        if sorted(z.namelist())!=sorted(MEMBERS):raise ValueError("Invalid pseudobulk member set")
        for name,expected in MEMBERS.items():
            with z.open(name) as f:
                if hashlib.file_digest(f,"sha256").hexdigest()!=expected:raise ValueError("Incorrect pseudobulk matrix/axis: "+name)
