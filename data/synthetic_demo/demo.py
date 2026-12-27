"""Analytic 20 mm closed cavity. All dimensions here are synthetic."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'src'))
from l1_sph_scrap_screener import compute_region_cad_volumes,evaluate_screening_gates

upper=np.array([[0,0,10],[20,0,10],[20,20,10],[0,20,10]],float)
lower=upper-[0,0,10]
faces=np.array([[0,1,2],[0,2,3]])
region=dict(name='left',axis='x',op='<',threshold_mm=10,min_fill_ratio=.7)
volume=compute_region_cad_volumes(upper,faces,lower,faces,[region])['left']
assert np.isclose(volume,2000),volume
for fill in [.8,.5]:
    metrics=dict(rho_init_ratio=1,starter_warn343_penetrations=0,vol_drift_pct=0,
                 true_billet_added_mass_pct=0,mean_force_imbalance_pct=0,
                 flywheel_energy_closure_err_pct=0,billet_ke_over_ie_bdc_pct=0,
                 force_at_eval_gap_tf=500,ke_fly_rem_at_eval_gap_kj=100,gap_min_bdc_mm=3,
                 regions={'left':dict(region_fill_ratio=fill)})
    result=evaluate_screening_gates(metrics,dict(rated_force_tf=1600,energy_max_kj=160),{},[region])
    print(volume,fill,result['verdict'])
    assert result['verdict'].startswith('PASS') == (fill>=.7)
