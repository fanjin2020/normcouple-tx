import hashlib,itertools,sys,tempfile,unittest
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/"01_download"),str(ROOT/"04_export"),str(ROOT/"03_analyze"),str(ROOT/"02_preprocess")]
from fetch import obtain,CATALOG
from cache import discover
from peer import Family
import ast
from unittest.mock import patch
from pseudobulk_identity import verify
from zipfile import ZipFile

def hit(p,i):
    p=np.array(p); ix=np.flatnonzero(np.sort(p)<=.05*np.arange(1,len(p)+1)/len(p))
    return bool(len(ix) and p[i]<=.05*(1+ix[-1])/len(p))

class Reproduction(unittest.TestCase):
    def test_numeric_assets_are_only_study_definitions(self):
        allowed={"02_preprocess/ensembl_entrez_one_to_one.csv.gz","03_analyze/renal/markers.csv",
                 "03_analyze/mixtures/panel/fixed_marker_panels.csv","03_analyze/mixtures/panel/complete_test_gene_families.csv"}
        suffixes={".csv",".gz",".zip",".npz",".npy",".bin",".pdf",".png",".xlsx",".docx",".rds",".tsv"}
        found={p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*") if p.is_file() and ".git" not in p.parts and p.suffix.lower() in suffixes}
        self.assertEqual(found,allowed)
    def test_input_manifest(self):
        for n,r in CATALOG.items():
            self.assertEqual(Path(n).name,n)
            self.assertRegex(r["sha256"],r"^[0-9a-f]{64}$");self.assertTrue(all(s.startswith("https://") for s in r["urls"]))
    def test_download_guards(self):
        with tempfile.TemporaryDirectory() as td:
            base=Path(td);dest=base/"dest";dest.mkdir();entry={"urls":[],"sha256":hashlib.sha256(b"v1").hexdigest()}
            with self.assertRaises(RuntimeError):obtain("object",entry,dest,[],True)
            (base/"object").write_bytes(b"wrong")
            with self.assertRaises(ValueError):obtain("object",entry,dest,[base],True)
            self.assertFalse(any(dest.iterdir()))
            (base/"object").write_bytes(b"v1");obtain("object",entry,dest,[base],True)
            (dest/"object").write_bytes(b"v2")
            with self.assertRaises(ValueError):obtain("object",entry,dest,[base],True)
    def test_pd_container_requires_each_axis(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"invalid.npz"
            with ZipFile(p,"w") as z:z.writestr("counts.npy",b"")
            with self.assertRaises(ValueError):verify(p)
    def test_cache_aliases_and_mismatched_copies(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);a=root/"a";b=root/"b";out=root/"run"/"raw"
            for d in (a,b,out):d.mkdir(parents=True)
            (a/"alias.gz").write_bytes(b"wrong");(b/"upstream.gz").write_bytes(b"valid")
            entry={"sha256":hashlib.sha256(b"valid").hexdigest(),"urls":["https://example.org/upstream.gz?download=1"]}
            found,bad=discover({"alias.gz":entry},[root],exclude=[out])
            self.assertEqual(found,{"alias.gz":b/"upstream.gz"});self.assertEqual(bad,{"alias.gz":1})
            used=[];self.assertEqual(obtain("alias.gz",entry,out,[a],True,found["alias.gz"],used),"verified-local-mirror")
            self.assertEqual((out/"alias.gz").read_bytes(),b"valid");self.assertEqual(used,[str((b/"upstream.gz").resolve())])
    def test_core_can_run_offline_without_other_tracks(self):
        required={"GSE174367_snRNA-seq_cell_meta.csv.gz","GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5",
                  "GSE125583_RAW.tar","GSE125583_family.soft.gz","GSE53697_RNAseq_AD.txt.gz","GSE53697_family.soft.gz"}
        self.assertTrue(required <= {k for k,v in CATALOG.items() if "core" in v["tracks"]})
    def test_partial_run_is_not_full_validation(self):
        from compare_run import check,full_inventory
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(FileNotFoundError):full_inventory(Path(td))
            with patch("compare_run.full_inventory"):
                with self.assertRaisesRegex(ValueError,"missing endpoint"):check(Path(td),full=True)
    def test_empty_physical_check_is_not_a_pass(self):
        from compare_run import check
        with tempfile.TemporaryDirectory() as td:
            d=Path(td)/"results"/"physical";d.mkdir(parents=True)
            (d/"mixture_independent_check.csv").write_text("source,predictions,max_abs_delta\n",encoding="utf8")
            with self.assertRaisesRegex(ValueError,"two complete"):check(Path(td))
    def test_peer_comparison_requires_six_complete_pairs(self):
        from tables import export_peer_comparison, read
        pairs = [f"cortex/{r}/{m}" for r in ("LIBD", "SEAAD") for m in ("hc3", "voom")]
        pairs += ["blood/all59", "blood/shared_flowcell47"]
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            dest = root / "comparison.csv"
            for pair in pairs:
                f = root / pair / "peer_summary.csv"
                f.parent.mkdir(parents=True)
                f.write_text("direction,changes,positive\ngain,3,1\nloss,2,2\n", encoding="utf-8")
            export_peer_comparison(root, dest)
            records = read(dest)
            self.assertEqual(len(records), 13)
            self.assertEqual(list(records[-1].values()), ["pooled", "all", "30", "12", "18"])
            f.write_text("direction,changes,positive\ngain,3,1\nloss,2,3\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "invalid crossing counts"):
                export_peer_comparison(root, dest)
            f.unlink()
            with self.assertRaises(FileNotFoundError):
                export_peer_comparison(root, dest)
    def test_portable_source_fingerprint_includes_runtime_locks(self):
        import reproduce
        with tempfile.TemporaryDirectory() as td:
            d=Path(td);sub=d/"environment";sub.mkdir()
            files={"environment/A.txt":b"one","environment/a.R":b"two","run.sh":b"launcher","reproduce.py":b"driver"}
            for name,data in files.items():(d/name).write_bytes(data)
            expected="".join(f"{n}:{hashlib.sha256(files[n]).hexdigest()}\n" for n in sorted(files))
            with patch.object(reproduce,"ROOT",d):
                self.assertEqual(reproduce.source_version(),hashlib.sha256(expected.encode()).hexdigest())
    def test_figures_take_fit_outputs(self):
        for p in (ROOT/"05_figures").glob("*.py"):
            tree=ast.parse(p.read_text(encoding="utf8"))
            for node in ast.walk(tree):
                if isinstance(node,ast.Constant) and isinstance(node.value,str):
                    self.assertNotIn("publication/data",node.value)
                    self.assertFalse(any(node.value.endswith(x) for x in (".xlsx",".docx",".npz")),p.name)
    def test_driver_fetches_training_banks_for_cortex(self):
        sys.path.insert(0,str(ROOT))
        import reproduce
        self.assertIn("banks",reproduce.raw_inputs("cortex",None))
        with patch.object(reproduce,"call") as run:
            with tempfile.TemporaryDirectory() as tmp:
                w=Path(tmp);reproduce.rebuild_refs(w,w/"raw",w/"code",None)
                self.assertEqual(run.call_args_list[-1].args[3],"rebuild-inputs")
    def test_peer_minimality_against_exhaustive_bh(self):
        rng=np.random.default_rng(215)
        saw=set()
        for _ in range(80):
            a,b=rng.uniform(0,.095,(2,6));fam=Family(a,b)
            for i in range(6):
                wanted=hit(b,i)
                if hit(a,i)==wanted:continue
                saw.add(wanted);xs=[j for j in range(6) if j!=i]
                u=a.copy();u[i]=b[i]
                def meets(sub):
                    v=u.copy();q=list(sub);v[q]=b[q];return hit(v,i)==wanted
                best=next(k for k in range(6) if any(meets(s) for s in itertools.combinations(xs,k)))
                witness=fam.witness(i,wanted)
                self.assertEqual(len(witness),best);self.assertNotIn(i,witness);self.assertTrue(meets(witness))
        self.assertEqual(saw,{False,True})
    def test_fixed_rank_ties(self):
        a=np.array([0,.025,.5,.9]);b=np.array([0,.025,.025,.025])
        fam=Family(a,b)
        for i in (2,3):
            selected=fam.witness(i,True);v=a.copy();v[i]=b[i];v[selected]=b[selected]
            self.assertTrue(hit(v,i))
if __name__=="__main__":unittest.main()
