import numpy as np
from pathlib import Path
import os,subprocess,re,json,csv
root=Path(__file__).resolve().parents[1]
for d in root.glob('data/exp3[b-c]*'):
 for case in json.loads(next(d.glob('*matrix.json')).read_text(encoding='utf8'))['cases']:
    c=case['case_id']
    p=next((root.parent/'rd-v2-exp3b').glob('suite_*/'+c))
    z=next(p.glob('*0000.rad')).read_text().split('/NODE\n')[1].split('/')[0].splitlines()
    start=float(z[-2].split()[-1])-60
    dt=float(next(p.glob('*0001.rad')).read_text().split('/ANIM/DT')[1].split()[1])
    with (d/(c+'T01.csv')).open() as file:
        reader=csv.reader(file)
        h=[x.strip() for x in next(reader)]
        a=np.array(list(reader),float)
    t=a[:,0]
    v=(a[:,h.index('Z-MOMENTUM')]-a[:,next(i for i,x in enumerate(h) if 'BILLET' in x and x.endswith('ZMOM'))])/(320e6/550**2)
    gap=start+np.r_[0,np.cumsum(np.diff(t)*(v[1:]+v[:-1])/2)]
    k=gap.argmin()+1
    target=case.get('metrics',{}).get('vtk_gap_mm')
    if target is None:
        rep=json.loads((d/(c+'_report.json')).read_text(encoding='utf8'))
        target=rep['defect_signatures_at_gap6']['vtk_gap_mm']
    frame=min(p.glob(c+'A[0-9]*'),key=lambda f:abs(np.interp((int(f.name[len(c)+1:])-1)*dt,t[:k],gap[:k])-target))
    actual=np.interp((int(frame.name[len(c)+1:])-1)*dt,t[:k],gap[:k])
    print(c,frame.name[-3:],actual,target,flush=True)
    vtk=subprocess.check_output([os.environ['ANIM_TO_VTK'],frame.name],cwd=p).decode().replace('\r','')
    xyz=np.fromstring(vtk.split('POINTS ')[1].split('\n',1)[1].split('CELLS')[0],sep=' ').reshape(-1,3)
    def field(name):
        return np.fromstring(re.split(r'SCALARS|VECTORS|CELL_DATA',vtk.split('SCALARS '+name+' ')[1].split('LOOKUP_TABLE default')[1])[0],sep=' ')
    rho=field('SPHELEM_Density')[field('PART_ID')==3]
    ids=field('NODE_ID')
    pts=xyz[(ids>=int(z[-2].split()[0])-len(rho))&(ids<int(z[-2].split()[0]))]
    assert len(pts)==len(rho) and rho.min()>0
    np.savez_compressed(d/(c+'.npz'),xyz=pts,density=rho,frame=frame.name,gap=actual,start=start)
