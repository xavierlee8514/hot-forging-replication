from pathlib import Path
import json,warnings,csv,os
os.environ.setdefault('SOURCE_DATE_EPOCH', '0')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
warnings.simplefilter('error',UserWarning)
root=Path(__file__).resolve().parents[1]
data=root/'data'
out=root/'paper/figures'
out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.size':16,'legend.fontsize':16,'axes.titlesize':17,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':14,'axes.grid':True,'axes.axisbelow':True,'grid.alpha':.18})
blue,orange,green,ink='#0072B2','#D55E00','#008660','#21344B'
colors=[blue,orange,'#97669B','#C88600']
def read(name):
    return json.loads(next(data.rglob(name+'.json')).read_text(encoding='utf-8-sig'))
def col(rows,key):
    return np.array([x[key] for x in rows])
def pair():
    return plt.subplots(1,2,figsize=(12,6.1),layout='constrained')[1]
def save(name):
    for ext in ['svg','pdf','png']:
        plt.savefig(out/(name+'.'+ext),bbox_inches='tight',dpi=600 if ext == 'png' else 300)
    import fitz
    with fitz.open(out/(name+'.pdf')) as pdf:
        page=pdf[0]
        spans=[span for block in page.get_text('dict')['blocks'] for line in block.get('lines',[])
               for span in line['spans'] if span['text'].strip()]
        boxes=[fitz.Rect(span['bbox']) for span in spans]
        clipped=[span['text'] for span,box in zip(spans,boxes) if not page.rect.contains(box)]
        overlaps=[(spans[i]['text'],spans[j]['text']) for i,box in enumerate(boxes)
                  for j in range(i) if (box & boxes[j]).get_area() > 0.1]
        width_fraction = .96 if name.startswith('fig1_') else .98
        width_bp = 210 / 25.4 * 72 - 2 * .88 * 72  # A4, 0.88-inch margins
        size=min(span['size'] for span in spans)*width_bp*width_fraction/page.rect.width
        print(name, 'overlaps', overlaps, 'clipped', clipped, 'min pt', round(size,2))
        threshold = 8.2 if name.startswith(('fig7_', 'fig8_')) else 8.0
        if overlaps or clipped or size < threshold:
            raise ValueError(name)
    plt.close()
def label(a,title,x,y):
    a.set(title=title,xlabel=x,ylabel=y)
def legend(a,n=2):
    a.legend(loc='upper center',bbox_to_anchor=(.5,-.23),ncol=n,frameon=False)
def bars(a,x,y,c):
    b=a.bar(x,y,color=c,width=.57)
    a.bar_label(b,fmt='%.2f',padding=4,fontsize=plt.rcParams["font.size"])
    a.margins(y=.2)
fig,ax=plt.subplots(figsize=(11,5.7))
ax.set(xlim=(0,1),ylim=(0,1))
ax.axis('off')
def node(x,y,title,color):
    ax.text(x,y,title,ha='center',va='center',color='white',weight='bold',linespacing=1.5,
            bbox=dict(fc=color,ec='none',pad=10))

node(.26,.84,'L0   Geometry and stock',blue)
node(.26,.51,'L1   Oracle-free SPH\nPreform and finish',green)
node(.26,.17,'DEFORM sign-off',ink)
node(.76,.84,'Completed DEFORM\nreference',ink)
node(.76,.17,'External validation\n& audit',blue)
for x,y0,y1,style in [(.26,.76,.63,'-'),(.26,.39,.25,'-'),(.76,.72,.30,'--')]:
    ax.annotate('',(x,y1),(x,y0),arrowprops=dict(arrowstyle='->',ls=style,color=ink,lw=2))
ax.annotate('',(.594,.17),(.404,.17),arrowprops=dict(arrowstyle='->',color=ink,lw=2))
ax.text(.26,.01,'Proposed Linux route: PETSc / MUMPS + MMG3D',ha='left',va='top')
save('fig1_architecture')


def baseline_figure():
    specs = root / 'baseline' / 'data'
    geo = json.loads((specs / 'fin80_l0_geometry_readback.json').read_text(encoding='utf-8'))
    run = json.loads((specs / 's3_deform_trajectory_readback.json').read_text(encoding='utf-8'))
    with np.load(data / 'exp3b_v3_s2_to_s3' / 'POS_S2_GOOD.npz') as snapshot:
        x, y, z = snapshot['xyz'].T
        snapshot_gap = float(snapshot['gap'])
    zones = geo['distribution']['zones']
    bounds = np.array([zone['x_mm'][0] for zone in zones] + [zones[-1]['x_mm'][1]])
    fractions = col(zones, 'volume_fraction')
    if not np.allclose(col(zones, 'volume_mm3') / geo['V_net_hot_mm3'], fractions):
        raise ValueError('Inconsistent S3 zone shares')
    z_boss = run['supplementary_readbacks']['exp2b_summary.json']['neg_y_boss_z_max_gold_mm']
    gap, load, cold, hot = (col(run['frames'], k) for k in
                            ('gap_mm', 'load_tf', 'temperature_min_C', 'temperature_max_C'))
    if not (np.all(np.diff(gap) < 0) and np.all(cold <= hot)
            and load.argmax() == len(gap)-1 and np.isclose(load[-1], run['terminal_axial_loads_tf'][1])):
        raise ValueError('Inconsistent S3 closing sequence or terminal load')

    # The particle cloud and the cavity are different geometries. Keep both in native mm.
    fig = plt.figure(figsize=(13.7, 11.4))
    a = fig.add_axes([.075, .585, .390, .325])
    b = fig.add_axes([.558, .585, .390, .325])
    c = fig.add_axes([.075, .105, .390, .322])
    d = fig.add_axes([.592, .105, .340, .322])
    for axis, title in [(a, '(a)  Plan view'), (b, '(b)  Front elevation'),
                        (c, '(c)  S3 cavity volume by zone'), (d, '(d)  S3 closing stroke')]:
        fig.text(axis.get_position().x0, axis.get_position().y1+.032, title,
                 color=ink, fontsize=21, weight='bold')
    for axis in (a,b):
        axis.set(xlim=(-180, 180), ylim=(-116, 134), xticks=[-150, -75, 0, 75, 150], xlabel='X (mm)')
        axis.set_aspect('equal', adjustable='box')
        axis.grid(False)
    a.set(yticks=[-75, 0, 75], ylabel='Y (mm)')
    order = np.argsort(z, kind='stable')
    plan = a.scatter(x[order], y[order], c=z[order], cmap='viridis', s=4, rasterized=True)
    key = fig.add_axes([.353, .962, .112, .012])
    fig.colorbar(plan, cax=key, orientation='horizontal', ticks=[-30,0,30])
    fig.text(.257, .95, 'Z (mm)', color=ink)
    a.annotate('', (bounds[0], 103), (bounds[-1], 103),
               arrowprops=dict(arrowstyle='<->', color=ink, lw=2, shrinkA=0, shrinkB=0))
    a.text(0, 112, f'S3 span  {np.ptp(bounds):.1f} mm', ha='center', color=ink)
    for sign, name in [(-1, '−X arm'), (1, '+X arm')]:
        a.annotate(name, (sign*127, 31), (sign*128, -16), ha='center',
                   arrowprops=dict(arrowstyle='->', color=ink, lw=1.6))
    a.text(0, -108, '−Y blind boss', ha='center', color=ink)
    b.set(yticks=[-40, 0, 40], ylabel='Z (mm)')
    b.text(0, 108, f'SPH   |   {snapshot_gap:.3f} mm gap', ha='center', color=ink)
    boss = (abs(x) < 28) & (y < -54)
    b.scatter(x, z, color='#7899AE', s=4, rasterized=True)
    b.scatter(x[boss], z[boss], color=orange, s=4, rasterized=True)
    b.axhline(0, color=ink, lw=1.8, ls='--')
    b.plot([-32, 32], [z_boss]*2, lw=2.5, color=orange)
    b.annotate(f'S3 boss   Z max = {z_boss:.2f} mm', (0,z_boss), (0,68),
               ha='center', color=orange, arrowprops=dict(arrowstyle='->',color=orange,lw=1.6))
    b.text(0, -68, 'Parting plane   Z = 0', color=ink, ha='center')
    b.text(0, -103, '−Y boss particles', color=orange, ha='center')
    # Exact slab boundaries on a common X axis. Independent rounding gives 100.1%.
    centers = (bounds[:-1] + bounds[1:]) / 2
    rects = c.bar(centers, 100*fractions, width=np.diff(bounds), color=[blue,blue,green,blue,blue],
                  edgecolor='white', linewidth=2)
    c.bar_label(rects, labels=[f'{v:.1%}' for v in fractions], padding=5)
    c.set(xlim=(bounds[0]-6, bounds[-1]+6), ylim=(0,52), yticks=[0,10,20,30,40,50],
          xlabel='X boundary (mm)', ylabel='Net volume (%)')
    c.set_xticks(bounds, [f'{v:g}' if v.is_integer() else f'{v:.1f}' for v in bounds],
                 rotation=30, ha='right')
    c.tick_params(axis='x', pad=15)
    c.text(centers[2], 20, 'Central\nboss', color='white', ha='center', va='center', linespacing=1.35)
    c.grid(False)
    d.grid(False)
    right = d.twinx()
    right.grid(False)
    right.spines['right'].set_visible(True)
    d.set(xlim=(gap[0]+1, gap[-1]-1), ylim=(0,1700), xticks=[50,40,30,20,10,2],
          yticks=[0,400,800,1200,1600], xlabel='Die gap (mm)', ylabel='Axial load (tf)')
    right.set(ylim=(710,1250), yticks=[750,850,950,1050,1150,1250], ylabel='Temperature (°C)')
    d.plot(gap,load,color=ink,lw=3)
    right.plot(gap,cold,color=blue,ls='--',lw=3)
    right.plot(gap,hot,color=orange,ls='-.',lw=3)
    d.scatter(gap[-1],load[-1],color=ink,s=55,zorder=4)
    d.text(.035,.67,f'Peak   {load[-1]:,.1f} tf',transform=d.transAxes,color=ink,weight='bold')
    d.text(.035,.56,f'Gap   {gap[0]:.1f} → {gap[-1]:.2f} mm',transform=d.transAxes,color=ink)
    right.text(.035,.97,'T max',transform=right.transAxes,color=orange,va='top')
    right.text(.035,.415,'T min',transform=right.transAxes,color=blue)
    fig.text(.592, .015, f'Chill   {cold[0]:.1f} → {cold.min():.1f} → {cold[-1]:.1f} °C', color=blue)
    save('fig2_baseline_part_and_deform')

with plt.rc_context({'font.size': 19}):
    baseline_figure()

a,b=pair()
tr=read('*part2*')['trials']
x=np.arange(len(tr))
wall=col(tr,'wall_s')
full={t['trial'].split('_')[1]:t['wall_s'] for t in tr if not t['partial']}
logs=col(tr,'deform_logs')
fem=col(logs,'fem_s')
rem=col(logs,'remesh_s')
for y,base,c,key in [(fem,0,blue,'FEM'),(rem,fem,orange,'Remeshing'),(wall-fem-rem,fem+rem,'#B9C6D3','Overhead')]:
    a.bar(x,y,bottom=base,color=c,label=key)
a.set_xticks(x,[t['trial'][3:5]+('*' if t['partial'] else '') for t in tr])
for i,v in enumerate(wall):
    a.text(i,v+3,f'{v:.2f}',ha='center',fontsize=16)
a.set_ylim(0,max(wall)*1.2)
label(a,f'(a)  c9i   |   B3 to B4: {100*(1-full["B4"]/full["B3"]):.1f}% saved','Configuration (* timeout)','Wall time (s)')
legend(a,3)
f,m,count=read('stroke')['values']
s=m/(f+m)
n=np.geomspace(1,128)
b.semilogx(n,1/(s+(1-s)/n),color=blue)
b.set_xticks([1,2,4,8,16,32,64,128],labels=['1','2','4','8','16','32','64','128'])
b.minorticks_off()
b.axhline(1/s,ls='--',color=orange,label=f'Ceiling {1/s:.2f}x')
label(b,f'(b)  {count} remeshes   |   {s:.1%} serial','Relative FEM throughput','Full-stroke speedup (x)')
legend(b)
save('fig3_exp1_deform_ipc')
a,b=pair()
tet=read('exp2b_summary')
ref=read('exp2_verdict_summary')['deform_samples']
def gold(a):
    a.plot(col(ref,'gap_mm'),col(ref,'deform_gold_tf'),'o-',ms=4,color=ink,label='DEFORM')
ram,mape,peak,loss,stop=read('benchmark')['values']
d=next(data.glob('exp2_*'))
z=np.loadtxt(next(d.glob('*T01.csv')),delimiter=',',skiprows=1)
t,u=np.loadtxt(d/'stroke.csv',delimiter=',').T
gap=u[-1]+read('*TET4_meta')['gap_end_mm']-np.interp((z[1:,0]+z[:-1,0])/2,t,u)
force=abs(np.diff(z[:,47])/np.diff(z[:,0]))/9806.65
samples=[r for r in ref if 6 <= r['gap_mm'] <= 18]
paired_gap=col(samples,'gap_mm')
reference=col(samples,'deform_gold_tf')
predicted=np.interp(paired_gap,gap[::-1],force[::-1])
residual=predicted-reference
ape=100*abs(residual/reference)
if len(samples)!=7 or not np.all(np.diff(gap)<0) or round(ape.mean(),4)!=2.5419:
    raise ValueError("Unexpected SPH comparison grid or error")
with (d/'exp2_paired_comparison.csv').open('r',newline='') as stream:
    reader=list(csv.reader(stream))
    if reader[0]!=['gap_mm','deform_tf','sph_tf','residual_tf','absolute_pct_error']:
        raise ValueError("Archived exp2_paired_comparison.csv header mismatch")
    archived=np.array(reader[1:],dtype=float)
recomputed=np.column_stack([paired_gap,reference,predicted,residual,ape])
if archived.shape!=recomputed.shape or not np.allclose(archived,recomputed,rtol=1e-9,atol=1e-9):
    raise ValueError("Archived exp2_paired_comparison.csv does not match recomputed values")
print(f"exp2_paired_comparison.csv validated read-only, {len(archived)} pairs, MAPE {ape.mean():.4f}%")
a.scatter(paired_gap,predicted,facecolors='white',edgecolors=blue,s=65,zorder=5,label='SPH pairs')
a.axvspan(6,18,color=green,alpha=.12)
a.axvspan(0,5,color=orange,alpha=.12)
a.plot(gap,force,color=blue,label='SPH curve')
gold(a)
a.scatter(read('benchmark')['reference_gap_mm'],peak,color=ink,label='DEFORM peak')
a.scatter(gap[force.argmax()],force.max(),color=blue)

a.text(.04,.94,f'Reproduced 7-pt MAPE = {ape.mean():.2f}% (6\u201318 mm)',transform=a.transAxes,va='top')

a.set_ylim(0,2200)
a.text(.04,.83,f'Verdict ref: {mape}%',transform=a.transAxes,va='top')
a.text(8,1220,f'Peak loads (tf)\nSPH {force.max():.1f}   /   DEFORM {peak:,.1f}',linespacing=1.5)
a.axvline(stop,ls=':',color=orange,label='Tet4 limit')
a.invert_xaxis()
label(a,'(a)  Bulk filling and peak loads','Die gap (mm)','Axial load (tf)')
legend(a,2)
sc=read('strong_scaling_results')
x=col(sc,'threads')
b.plot(x,x,'--',color=ink,label='Ideal')
v=col(sc,'engine_elapsed_s')
reported=read('benchmark')['engine_s']
b.plot(x,reported[0]/np.array(reported),'s--',color=orange,label='Verdict timing')
b.plot(x,v[0]/v,'o-',color=blue,label='JSON engine')
b.set_xticks(x)
label(b,f'(b)  {v[0]/v[-1]:.2f}x engine | {reported[0]/reported[-1]:.2f}x report','Threads','Speedup (x)')
legend(b,2)
save('fig4_exp2_sph_vs_deform')
a,b=pair()
rows=[r for r in tet['segments'] if r.get('remesh')]
if len(rows)!=10 or sum(r['normal_termination'] for r in rows)!=5:
    raise ValueError('Expected five normal and five aborted remesh segments')
a.plot(col(rows,'gap_achieved_mm'),col(rows,'force_upper_full_tf'),color=orange)
for normal,marker,key in [(True,'o','Normal'),(False,'x','Aborted')]:
    subset=[r for r in rows if r['normal_termination']==normal]
    a.scatter(col(subset,'gap_achieved_mm'),col(subset,'force_upper_full_tf'),marker=marker,
              color=orange,s=85,label=key,zorder=5)
gold(a)
end=rows[-1]
a.annotate(f"Stall at {end['gap_achieved_mm']:.2f} mm (SEG10, +{read('failure')['values'][0]}%)",
           (end['gap_achieved_mm'],end['force_upper_full_tf']),xytext=(19,1120),
           arrowprops=dict(arrowstyle='->',shrinkB=0))
a.set_ylim(0,1250)
a.invert_xaxis()
label(a,'(a)  Tet4 segment endpoints','Die gap (mm)','Axial load (tf)')
legend(a)
drift=[x['remesh']['vol_err_after_corr_pct'] for x in rows if x.get('remesh')]
b.plot(np.arange(1,len(drift)+1),drift,'o-',color=orange)
b.annotate(f'{drift[5]:.2f}% to {drift[6]:.2f}%', (7,drift[6]), xytext=(4,-1.25),
           arrowprops=dict(arrowstyle='->'))
b.set_xticks(range(1,11))
b.axhspan(-.5,.5,color=green,alpha=.13,label='+/-0.5% tolerance')
label(b,f'(b)  VTK / Gmsh   |   {drift[-1]:.2f}% drift','Remesh index','Volume error (%)')
legend(b)
save('fig5_exp2b_remesh_failure')
a,b=pair()
ledger=read('e2e_ledger')
fixed,base=read('campaign')['values']
x=np.array([1,5,10,20,50,100])
k=np.where(x<=20,np.maximum(3,np.rint(x*ledger['stage1_summary']['passed']/ledger['stage1_summary']['total'])),read('e2e*')['honest_speedup_scenarios']['campaign_100_candidates']['k_promoted_to_sph'])
k=np.minimum(x,k)
speed=x*base/(fixed+ledger['stage3_summary']['wall_s_total']/60+k*ledger['stage2_summary']['wall_s_total']/60+x*ledger['stage1_summary']['wall_s']/600)
a.plot(x,speed,'o--',color=blue,label='Cost model')
for row in ledger['honest_speedup_scenarios'].values():
    n=row['n_candidates']
    y=row['honest_speedup_x']
    a.scatter(n,y,color=orange)
    a.annotate(f'{n}: {y:.2f}x',(n,y),xytext=(0,10),textcoords='offset points',ha='center')
a.margins(.13,.17)
label(a,'(a)  Projected campaign savings','Candidates','Speedup (x)')
v2=read('exp3b_v2*')['cases']
bars(b,list('ABCD'),col(v2,'gap_bdc_mm'),blue)
label(b,'(b)  Oval stock   |   all four rejected','Case','Minimum gap (mm)')
c=b.twinx()
c.grid(False)
c.plot(list('ABCD'),col(v2,'boss_vol_cm3'),'D--',color=orange)
c.set_ylabel('-Y boss volume (cm3)',color=orange)
save('fig6_exp3_pipeline_and_oval_ablation')
for finish in [False,True]:
    plt.rcParams.update({'font.size':20,'legend.fontsize':20,'axes.titlesize':21})
    d=next(data.glob('exp3b_v3*' if finish else 'exp3c_*'))
    cases=read('exp3b_v3*matrix' if finish else 'exp3c*')['cases']
    fig=plt.figure(figsize=(14,10),layout='constrained')
    grid=fig.add_gridspec(2,4,height_ratios=[1.3,1])
    a,b=[fig.add_subplot(grid[0,i:i+2]) for i in [0,2]]
    names=['Nominal','Underweight','Offset' if finish else 'Straight','Overweight']
    maps=[]
    for i,row in enumerate(cases):
        key=row['case_id']
        snap=np.load(d/(key+'.npz'))
        if finish:
            with (d/(key+'T01.csv')).open() as file:
                rd=csv.reader(file)
                h=[s.strip() for s in next(rd)]
                z=np.array(list(rd),float)
            t=z[:,0]
            press=read('press')
            mass=2*press['energy_max_kj']*1e6/press['v0_mm_s']**2
            v=(z[:,h.index('Z-MOMENTUM')]-z[:,next(j for j,s in enumerate(h) if 'BILLET' in s and s.endswith('ZMOM'))])/mass
            gap=snap['start']+np.r_[0,np.cumsum(np.diff(t)*(v[1:]+v[:-1])/2)]
            k=gap.argmin()+1
            a.plot((gap[1:k]+gap[:k-1])/2,abs(mass*np.diff(v[:k])/np.diff(t[:k]))/9806.65,color=colors[i],label=names[i])
            b.plot(gap[:k],mass*v[:k]**2/2e6,color=colors[i])
        else:
            ratios=[x['region_fill_ratio']*100 for x in row['metrics']['regions'].values()]
            rect=a.bar(np.arange(3)+(i-1.5)*.2,ratios,.19,color=colors[i],label=names[i])

        ax=fig.add_subplot(grid[1,i],sharex=maps[0] if maps else None,sharey=maps[0] if maps else None)
        maps.append(ax)
        x,y,z=snap['xyz'].T
        order=z.argsort()
        ax.scatter(x[order],y[order],c=z[order],s=2,rasterized=True,cmap='viridis',vmin=-45,vmax=45)
        ax.set_xlim(-195,195)
        ax.set_xticks([-100,0,100])
        ax.set_ylim(-115,145)
        ax.set_aspect('equal',adjustable='box')
        ax.grid(False)
        ok=row['predicted'].startswith('PASS')
        ax.set_title(f"({chr(99+i)}) {names[i]}\n{snap['gap']:.2f} mm",fontsize=20,linespacing=1.5)
        if not i:
            ax.set_ylabel('Y (mm)')
        ax.text(.5,.02,'-Y boss' if finish else '-Y stem',transform=ax.transAxes,ha='center',bbox=dict(fc='white',ec='none',alpha=.85))
        ax.text(.04,.9,'PASS' if ok else 'REJECT',transform=ax.transAxes,color='white',bbox=dict(fc=green if ok else orange,ec='none'))
    if finish:
        for ax,bounds,title,unit in [(a,(400,700),'(a)  Finish load','Force (tf)'),(b,(65,160),'(b)  Flywheel reserve','Energy (kJ)')]:
            ax.axvspan(5,6,color=ink,alpha=.06)
            ax.axvline(6,ls=':',color=ink)
            ax.axhspan(*bounds,color=green,alpha=.1)
            ax.set_xlim(26,-1)
            label(ax,title,'Die gap (mm)',unit)
        name='fig8_stage2_finish_s2_to_s3'
    else:
        a.set_xticks(range(3),['-Y stem','+X arm','-X arm'])
        a.set_ylim(0,165)
        a.axhline(read('fill')['values'][0]*100,color=ink,ls='--')
        label(a,'(a)  Cavity occupancy   |   70% gate','CAD region','Fill (%)')
        bars(b,names,[x['metrics']['ke_fly_rem_at_eval_gap_kj'] for x in cases],colors)
        threshold=read('gate_cfg').get('min_ke_rem_ratio',.25)*read('press')['energy_max_kj']
        b.axhline(threshold,color=ink,ls='--')
        b.set_ylim(0,145)
        b.set_xticks(range(4),['Nominal','Light','Straight','Overweight'],rotation=25,ha='center')
        b.text(.02,.96,f'25% ({threshold:g} kJ)',transform=b.transAxes,va='top')
        b.annotate(f"Run-end @ {cases[-1]['metrics']['gap_min_bdc_mm']:.2f} mm",(3.23,cases[-1]['metrics']['ke_fly_rem_at_eval_gap_kj']),xytext=(3.23,98),ha='right',
                   arrowprops=dict(arrowstyle='->',connectionstyle='arc3,rad=-.07'))
        label(b,'(b)  Flywheel reserve','Preform','Energy (kJ)')
        name='fig7_stage1_preform_s1_to_s2'
    legend(a,2)
    fig.supxlabel('X (mm)     |     Particle height increases from purple to yellow',fontsize=20)
    save(name)
