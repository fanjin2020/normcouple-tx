import sys
from pathlib import Path
import numpy as np
import pandas as pd
up, raw, out = map(lambda s:Path(s).resolve(), sys.argv[1:])
if (np.__version__,pd.__version__)!=("2.2.6","2.2.3"): raise RuntimeError("Use the pinned reference-bank environment.")
sys.path.insert(0,str(up));sys.path.insert(0,str(up/"kernels/markers"))
from pipeline.imaging_audit import matched_inputs
from anchor_core import metadata,pseudobulk,META,COUNTS
DEFINITIONS=up/"publication/input_definitions"
def panels():
    frame = pd.read_csv(DEFINITIONS / 'fixed_marker_panels.csv')
    marker = frame[(frame.reference == 'LIBD') & (frame.target == 'GSE174367')].copy()
    ids = pd.read_csv(DEFINITIONS / 'complete_test_gene_families.csv')
    test = ids[(ids.reference_source == 'LIBD') & (ids.role == 'test') & ids.included].gene_id.tolist()
    if (len(test) != 100 or len(set(test)) != 100 or marker.gene_id.duplicated().any()
            or set(test) & set(marker.gene_id) or set(marker.marker_class) != set(range(1, 8))):
        raise ValueError('Invalid fixed LIBD external panels')
    return test, marker


def paired_counts(paths, test, marker):
    """Transfer the observed, equal-depth assay contrast, not an estimated disease effect."""
    counts, libraries, _, _ = matched_inputs(paths['DLPFC_bulk_counts.txt'].parent)
    library = pd.read_csv(paths["library_type.csv"]).rename(columns={'Dataset': 'run'})
    if library.run.duplicated().any():
        raise ValueError('The public run identifiers are not unique')
    libraries['run'] = libraries.library.str.split('_', n=1).str[0]
    libraries = libraries.merge(library, on='run', validate='many_to_one', how='left')
    if libraries[['round', 'library_type']].isna().any().any():
        raise ValueError('Missing author library labels')
    shared = counts.index.intersection(test)
    if len(shared) < 80:
        raise ValueError('Too few fixed test genes in the study counts')
    counts = counts.astype(float)
    if not np.isfinite(counts).all().all() or counts.lt(0).any().any() or counts.sum().le(0).any():
        raise ValueError('Invalid bulk counts')
    marker_in = counts.index.intersection(marker.gene_id)
    by_block, effects = [], []
    for (donor, block, run_round), rows in libraries.groupby(['donor', 'block', 'round'], sort=True):
        if rows.library_type.duplicated().any():
            raise ValueError('Ambiguous within-block and round protocol pair')
        if set(rows.library_type) != {'polyA', 'RiboZeroGold'}:
            continue
        slots = rows.set_index('library_type').library
        before = counts[slots.polyA]
        after = counts[slots.RiboZeroGold]
        b, a = before / before.sum() * 1e6, after / after.sum() * 1e6
        log_ratio = np.log((a.loc[shared] + .5) / (b.loc[shared] + .5))
        # Algebraically substitute the test rows only, after bringing the paired
        # libraries to the same depth. All markers remain at their baseline values.
        by_block.append(dict(donor=donor, block=block, round=int(run_round),
            test_genes=len(shared), marker_genes=len(marker_in),
            polyA_reads=int(before.sum()), ribozero_reads=int(after.sum()),
            test_share_polyA=b.loc[shared].sum()/1e6, test_share_ribozero=a.loc[shared].sum()/1e6,
            total_relative_change=(a.loc[shared].sum() - b.loc[shared].sum())/1e6,
            median_absolute_test_log_ratio=float(np.median(np.abs(log_ratio)))))
        effects.append(pd.Series(log_ratio, name=donor))
    table = pd.DataFrame(by_block)
    if table.empty or table.donor.nunique() < 4:
        raise ValueError('Need at least four donors with verified assay pairs')
    # Blocks and rounds are not independent donors.
    shift = pd.DataFrame(effects).groupby(level=0).median().median().reindex(test, fill_value=0).to_numpy()
    return table, shift, len(shared)



paths={p.name:p for p in raw.iterdir() if p.is_file()}
test,markers=panels(); pairs,shift,_=paired_counts(paths,test,markers)
pairs.to_csv(out/"paired_libraries.csv",index=False)
pd.DataFrame(dict(gene_id=test,applied_count_multiplier=np.exp(np.clip(shift,-np.log(4),np.log(4))))).to_csv(out/"doses.csv",index=False)
cells,_,_=metadata(raw/META)
genes,symbols,matrix,groups,report=pseudobulk(raw/COUNTS,cells)
np.savez_compressed(out/"pseudobulk.npz",genes=genes.to_numpy(dtype=str),symbols=symbols.astype(str),counts=matrix,groups=groups.to_numpy(dtype=str))
from pseudobulk_identity import verify
verify(out/"pseudobulk.npz")
