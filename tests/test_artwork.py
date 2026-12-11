"""Run in the plotting environment; these fixtures contain no manuscript results."""
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"05_figures"))

@unittest.skipUnless(all(importlib.util.find_spec(k) for k in ("matplotlib","numpy","scipy")), "plotting profile required")
class Artwork(unittest.TestCase):
    def test_little_endian_witness_and_temporary_entry(self):
        from figure2 import classes,witnesses
        records=[dict(gene=str(i),endpoint_A="0",endpoint_B="0",**{"class":"never_selected"}) for i in range(10)]
        records[8]["class"]="witnessed";records[1].update(endpoint_B="1",**{"class":"witnessed"})
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/"grid";b=bytearray(402)
            for j in range(20,31):b[2*j+1]=1
            for j in range(187,201):b[2*j]=2
            f.write_bytes(b)
            self.assertEqual(witnesses(f,*classes(records)).tolist(),[-1,94,-1,-1,-1,-1,-1,-1,10,-1])
            records[1],records[8]=records[8],records[1]
            with self.assertRaisesRegex(ValueError,"aligned"):witnesses(f,*classes(records))
            records[1]["endpoint_B"]="9"
            with self.assertRaisesRegex(ValueError,"endpoint"):classes(records)

    def test_rank_bound_and_witness(self):
        from peer_figure import proof
        with tempfile.TemporaryDirectory() as td:
            d=Path(td)
            with gzip.open(d/"decisions.csv.gz","wt",newline="") as file:
                w=csv.writer(file);w.writerow(("gene","p0","p1","gate0","gate1"))
                for row in (("429",.034,.033),("5",.019,.2),("6",.022,.25),("7",.2,.3)):
                    w.writerow((*row,.0375,.0125))
            f=d/"peer_witnesses.csv"
            head="gene,direction,minimum_peers,witness_gene_ids\n";f.write_text(head+"429,loss,1,5\n")
            p=proof(d,d);self.assertEqual(p["minimum"],1);self.assertTrue(p["q0"]<=.05<p["qw"])
            f.write_text(head+"429,loss,1,7\n")
            with self.assertRaisesRegex(ValueError,"sufficiency"):proof(d,d)

    def test_receipts_reject_modified_data_missing_inputs_and_crossed_designs(self):
        from draw import verify_receipts
        def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);prep=work/"prepared/cortex";results=work/"results"
            def make(d,stage,track,deps):
                d.mkdir(parents=True);obj=d/"value";obj.write_bytes(b"x")
                receipt=d/".completed.json"
                receipt.write_text(json.dumps({"plan":{"version":"abc","stage":stage,"track":track,"dependencies":deps},"files":{"value":sha(obj)}}))
                return sha(receipt)
            h=make(prep,"preprocess","cortex",{})
            for track in ("cortex","blood","flow","core","mixtures"):make(results/track,"analyze",track,{"predecessor":h})
            verify_receipts(results,prep)
            v=results/"flow/value";v.write_bytes(b"y")
            with self.assertRaisesRegex(ValueError,"Changed input"):verify_receipts(results,prep)
            v.unlink()
            with self.assertRaisesRegex(ValueError,"inventory"):verify_receipts(results,prep)
            v.write_bytes(b"x");r=prep/".completed.json";r.write_bytes(r.read_bytes()+b" ")
            with self.assertRaisesRegex(ValueError,"different prepared"):verify_receipts(results,prep)
