"""Rank expression on the same columns within each organ. Covariate selection never uses P values."""
from common import *
from collections import Counter
from scipy.stats import rankdata, t
from scipy.special import stdtr
from patsy import dmatrix
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore',category=RuntimeWarning,message='invalid value encountered')
ers,gns,sids=ids('erv'),ids('gene'),ids('samples')
em,gm=matrix('erv'),matrix('gene')
ei={k:i for i,k in enumerate(ers)}
gi={k:i for i,k in enumerate(gns)}
em=np.vstack([em,gm[gi[H]]]);ei['host_as_x']=len(ers)
meta=read(OUT/'audit/sample_map.tsv').set_index('sample_id').loc[sids].reset_index()
sp=read(OUT/'nonoverlapping_cis_pairs.tsv')
base=read(P1/'audit/gtf_pair_intervals.tsv')[['locus_id','gene_id','gene_symbol','overlap_bp']]
base=pd.concat([base,pd.DataFrame([dict(locus_id='host_as_x',gene_id=G,gene_symbol='TBC1D20',overlap_bp=-1)])],ignore_index=True)
base=base.merge(sp[['locus_id','gene_id','host_class','shared_host_ids','strict_structure','terminal_UTR']],how='left',on=['locus_id','gene_id'],validate='one_to_one')
eix=np.array([ei[q] for q in base.locus_id]);gix=np.array([gi.get(q,-1) for q in base.gene_id])
# Retain the original pair-table index for each projection.
groups={k:v.to_numpy() for k,v in base[base.shared_host_ids.notna()].groupby(['locus_id','shared_host_ids']).groups.items()}
tri=((base.locus_id==T)&base.gene_id.isin([H,G]))|(base.locus_id=='host_as_x')
hist=read(P1/'all_pair_organ_statistics.tsv',usecols=['organ','locus_id','gene_id','rho_raw','partial_rho','p_partial'])
def bh(p):
    v=np.asarray(p);ok=np.isfinite(v);q=np.full(len(v),np.nan)
    if ok.any():q[ok]=multipletests(v[ok],method='fdr_bh')[1]
    return q
def ranks(x):
    a=rankdata(x,axis=1)
    a-=a.mean(axis=1)[:,None]
    return a
def norm(x):
    return np.sqrt((x*x).sum(axis=-1))
def pv(r,df):
    return 2*stdtr(df,-abs(r)*np.sqrt(df/np.maximum(1e-30,1-r*r)))
def ci(r,df,allow):
    se=1.959964/np.sqrt(np.maximum(1,df-1))
    z=np.arctanh(np.clip(r,-1+1e-15,1-1e-15))
    return np.where(allow,np.tanh(z-se),np.nan),np.where(allow,np.tanh(z+se),np.nan)
def max_ties(a):
    # zeros and other repeated values contribute equally to the modal tie.
    a=np.sort(a,axis=1); run=np.ones(len(a),dtype=int);best=run.copy()
    for j in range(1,a.shape[1]):
        run=np.where(a[:,j]==a[:,j-1],run+1,1);best=np.maximum(run,best)
    return a.shape[1]-best
def project(a,q):
    return a-(a@q)@q.T
def qr(z):
    if z.shape[1]==0:return z,1.,1.
    z=z-z.mean(axis=0); lens=norm(z.T)
    if min(lens)<1e-9:return None,np.inf,np.inf
    z=z/lens
    u,s,_=np.linalg.svd(z,full_matrices=False)
    if len(s)<z.shape[1] or s[-1]<1e-9:return None,np.inf,np.inf
    return u,s[0]/s[-1],np.diag(np.linalg.inv(z.T@z)).max()
def centered_age(m):
    return rankdata(m.days)[:,None]
def expression(m):
    ix=m.index.to_numpy()
    E=em[:,ix];GG=gm[:,ix]
    return ranks(E),ranks(GG),E.std(1,ddof=1),GG.std(1,ddof=1),max_ties(E),max_ties(GG)
def basic(m,prefix,expr):
    E,GG,sx,sy,nx,ny=expr;n=len(m)
    z=centered_age(m) if prefix=='M1' else np.empty((n,0))
    q,condition,vif=qr(z);df=n-2-z.shape[1]
    x=project(E,q);y=project(GG,q)
    lx=norm(x);ly=norm(y)
    with np.errstate(divide='ignore',invalid='ignore'):
        r=np.einsum('ij,ij->i',x[eix],y[gix])/(lx[eix]*ly[gix])
        fx=(lx[eix]/norm(E)[eix])**2;fy=(ly[gix]/norm(GG)[gix])**2
    r=np.clip(r,-1,1)
    status=np.select([gix<0,(sx[eix]<1e-8)|(sy[gix]<1e-8),(lx[eix]<1e-8)|(ly[gix]<1e-8)],['target_TPM_missing','constant_expression','non_identifiable'],default='ok')
    ok=status=='ok';r[~ok]=np.nan
    lo,hi=ci(r,df,(n>=25)&(df>=18)&(nx[eix]>=n/4)&(ny[gix]>=n/4))
    data=dict(rho=r,p=pv(r,df),n_tested=np.where(ok,n,0),df=np.where(ok,df,np.nan),status=status,n=np.where(gix<0,0,n),ci_low=lo,ci_high=hi,
              residual_fraction_erv=np.where(ok,fx,np.nan),residual_fraction_gene=np.where(ok,fy,np.nan),
              residual_sd_erv=np.where(ok,lx[eix]/np.sqrt(n-1),np.nan),residual_sd_gene=np.where(ok,ly[gix]/np.sqrt(n-1),np.nan))
    return pd.DataFrame({prefix+'_'+k:v for k,v in data.items()})
def fitted(m,expr,z):
    E,GG,sx,sy,nx,ny=expr;n=len(m)
    ans=pd.DataFrame(index=base.index,columns=['rho','p','df','ci_low','ci_high','residual_fraction_erv','residual_fraction_gene','residual_sd_erv','residual_sd_gene','design_condition','design_max_vif','n','n_ages','min_host_nonmodal'],dtype=float)
    status=np.full(len(base),'no_exonic_host',dtype=object)
    ans.loc[base.shared_host_ids.notna(),['n','n_ages']]=[n,m.days.nunique()]
    for (loc,hids),idx in groups.items():
        h=[gi.get(k,-1) for k in hids.split('|')]
        target=gix[idx]
        status[idx]='target_TPM_missing'
        valid=target>=0
        if not valid.any():continue
        idx=idx[valid];target=target[valid];ex=ei[loc]
        if min(h)<0:status[idx]='host_TPM_missing';continue
        if n-2-z.shape[1]-len(h)<8:status[idx]='insufficient_df';continue
        if any(sy[h]<1e-8):status[idx]='non_identifiable_constant_host';continue
        ans.loc[idx,'min_host_nonmodal']=min(ny[h])
        q,k,v=qr(np.column_stack([z,GG[h].T]))
        ans.loc[idx,['design_condition','design_max_vif']]=[k,v]
        if q is None:status[idx]='non_identifiable_design';continue
        if k>30 or v>20:status[idx]='unstable_design';continue
        x=project(E[ex:ex+1],q)[0];y=project(GG[target],q)
        lx=norm(x);ly=norm(y);df=n-2-q.shape[1]
        with np.errstate(divide='ignore',invalid='ignore'):
            fx=(lx/norm(E[ex]))**2;fy=(ly/norm(GG[target]))**2
            r=np.clip(y@x/(lx*ly),-1,1)
        ans.loc[idx,['df','residual_fraction_erv','residual_sd_erv']]=[df,fx,lx/np.sqrt(n-1)]
        ans.loc[idx,'residual_fraction_gene']=fy;ans.loc[idx,'residual_sd_gene']=ly/np.sqrt(n-1)
        st=np.select([(sx[ex]<1e-8)|(sy[target]<1e-8),(lx<1e-8)|(ly<1e-8),(fx<.05)|(fy<.05),
                      (nx[ex]<3)|(ny[target]<3)|(min(ny[h])<3)],
                      ['constant_expression','non_identifiable_residual','unstable_residual','unstable_ties'],default='ok')
        status[idx]=st; r[st!='ok']=np.nan
        lo,hi=ci(r,df,(n>=25)&(df>=18)&(nx[ex]>=n/4)&(ny[target]>=n/4)&(min(ny[h])>=n/4))
        ans.loc[idx,['rho','p','ci_low','ci_high']]=np.column_stack([r,pv(r,df),lo,hi])
    missing=np.isin(status,['target_TPM_missing','host_TPM_missing'])
    ans.loc[missing,['n','n_ages']]=0
    ans['n_tested']=np.where(status=='ok',n,0)
    ans['status']=status
    ans['fdr']=bh(ans.p)
    return ans
def basic_fdr(z,pref):
    mask=z.overlap_bp.eq(0);z.loc[mask,pref+'_fdr']=bh(z.loc[mask,pref+'_p'])
    mask=(z.locus_id!='host_as_x');z.loc[mask,pref+'_window_fdr']=bh(z.loc[mask,pref+'_p'])
    z.loc[tri,pref+'_trio_fdr']=bh(z.loc[tri,pref+'_p'])
def population(org,cohort):
    m=meta[meta.organ.eq(org)]
    return m[m.donor_id.notna()] if cohort=='known_donors' else m
def design(m,name):
    if name=='spline':
        if m.days.nunique()<8 or len(m)<18:return m,None,'insufficient_ages_or_n'
        # Three degrees of freedom for natural cubic spline of the age midrank (centering constraint).
        return m,np.asarray(dmatrix("cr(a, df=3, constraints='center') - 1",{'a':rankdata(m.days)})),'ok'
    col='sex' if name=='sex' else 'run_batch'
    if name=='batch':
        m=m[m[col].notna() & ~m[col].str.contains(r'\|',na=False)]
        tab=m.groupby(col).days.agg(['size','nunique']);m=m[m[col].isin(tab.index[(tab['size']>=3)&(tab['nunique']>=2)])]
    counts=m[col].value_counts()
    if len(counts)<2 or counts.min()<3 or len(m)-len(counts)-3<8:return m,None,'insufficient_replicated_levels_or_df'
    dum=pd.get_dummies(m[col],drop_first=True)
    return m,np.column_stack([centered_age(m),dum.to_numpy(float)]),'ok'
def boot(x,y,age,host,which,seed):
    # Resample whole rows together; recompute midranks and both residuals in each draw.
    B=1999;n=len(x);rng=np.random.default_rng(seed);idx=rng.integers(n,size=(B,n))
    X=ranks(x[idx]);Y=ranks(y[idx])
    def remove(A,Z):
        den=(Z*Z).sum(1)
        with np.errstate(invalid='ignore',divide='ignore'):
            return A-((A*Z).sum(1)/den)[:,None]*Z
    if which in ['M1','M2']:
        a=ranks(age[idx]);X=remove(X,a);Y=remove(Y,a)
    if which=='M2':
        h=remove(ranks(host[idx]),a);X=remove(X,h);Y=remove(Y,h)
    with np.errstate(invalid='ignore',divide='ignore'):
        r=(X*Y).sum(1)/(norm(X)*norm(Y))
    ok=np.isfinite(r)&(norm(X)>1e-8)&(norm(Y)>1e-8)
    if ok.mean()<.95:return np.nan,np.nan,int(ok.sum())
    return tuple(np.quantile(r[ok],[.025,.975]))+(int(ok.sum()),)
allrows=[];target=[];sens=[];design_log=[];samples=[];legacy=[]
for oc,org in enumerate(ORG):
 for ic,cohort in enumerate(['known_donors','all_libraries']):
    m=population(org,cohort);n=len(m);expr=expression(m)
    z=pd.concat([base,basic(m,'M0',expr),basic(m,'M1',expr)],axis=1)
    for pref in ['M0','M1']:basic_fdr(z,pref)
    if cohort=='all_libraries':
        a=z[z.locus_id.ne('host_as_x')].merge(hist[hist.organ==org],on=['locus_id','gene_id'],validate='one_to_one')
        for pa,pb in [('M0_rho','rho_raw'),('M1_rho','partial_rho'),('M1_p','p_partial')]:
            assert np.array_equal(a[pa].notna(),a[pb].notna())
            delta=(a[pa]-a[pb]).abs().max();assert delta<1e-9,(org,pa,delta)
            legacy.append((org,pa,len(a),a[pa].count(),delta))
    v=fitted(m,expr,centered_age(m))
    z=pd.concat([z,v.add_prefix('M2_')],axis=1);z['organ']=org;z['cohort']=cohort;z['n_cohort']=n;z['n_ages']=m.days.nunique()
    mask=z.M2_rho.notna();z.loc[mask,'M1_matched_fdr']=bh(z.loc[mask,'M1_p'])
    z['delta_rho']=z.M2_rho-z.M1_rho;z['delta_abs_rho']=abs(z.M2_rho)-abs(z.M1_rho)
    z['sign_flip']=(z.M1_rho*z.M2_rho<0).where(mask)
    s1=(abs(z.M1_rho)>.3)&(z.M1_matched_fdr<.05);s2=(abs(z.M2_rho)>.3)&(z.M2_fdr<.05)
    z['M1_matched_pass']=s1.where(mask);z['M2_pass']=s2.where(mask)
    z['change']=np.select([z.shared_host_ids.isna(),~mask,z.M1_rho*z.M2_rho<0,s1&~s2,s1&s2,z.delta_abs_rho>1e-10,z.delta_abs_rho< -1e-10],
       ['not_applicable','Unstable/Unknown','Direction-reversed','Lost','Retained','Strengthened','Attenuated'],default='Unchanged')
    z['adaptive_rho']=np.where(z.shared_host_ids.notna(),z.M2_rho,z.M1_rho)
    z['adaptive_p']=np.where(z.shared_host_ids.notna(),z.M2_p,z.M1_p)
    mask=z.overlap_bp.eq(0);z.loc[mask,'adaptive_fdr']=bh(z.loc[mask,'adaptive_p'])
    z['adaptive_model']=np.where(z.shared_host_ids.notna(),'M2','M1')
    allrows.append(z[mask].copy())
    for name in ('spline','sex','batch'):
        ms,ds,reason=design(m,name)
        design_log.append(dict(organ=org,cohort=cohort,model=name,status=reason,n=len(ms),n_ages=ms.days.nunique(),sample_ids='|'.join(ms.sample_id),
                               batch_levels='|'.join(sorted(ms.run_batch.dropna().unique())) if name=='batch' else None))
        if ds is None:
            unavailable=base.loc[base.shared_host_ids.notna(),['locus_id','gene_id']].copy()
            unavailable=unavailable.assign(organ=org,cohort=cohort,model=name,status=reason,n=len(ms),n_tested=0,n_ages=ms.days.nunique())
            sens.append(unavailable)
            continue
        xp=expr if ms.index.equals(m.index) else expression(ms)
        vs=fitted(ms,xp,ds)
        vb=v if ms.index.equals(m.index) else fitted(ms,xp,centered_age(ms))
        keep=base.shared_host_ids.notna();a=vs.loc[keep].copy()
        a['baseline_same_samples_rho']=vb.loc[keep,'rho'];a['baseline_same_samples_fdr']=vb.loc[keep,'fdr']
        for c in ['locus_id','gene_id']:a[c]=base.loc[keep,c]
        a['delta_rho']=a.rho-a.baseline_same_samples_rho;a['delta_abs_rho']=a.rho.abs()-a.baseline_same_samples_rho.abs()
        a['sign_flip']=(a.rho*a.baseline_same_samples_rho<0).where(a.rho.notna() & a.baseline_same_samples_rho.notna())
        a['organ']=org;a['cohort']=cohort;a['model']=name;sens.append(a)
    mi=m.index.to_numpy()
    for i in np.flatnonzero(tri):
        row=z.iloc[i];loc=row.locus_id;gene=row.gene_id
        xv=em[eix[i],mi];yv=gm[gix[i],mi]
        for typ in (['M0','M1','M2'] if loc==T and gene==G else ['M0','M1']):
            pref=typ+'_'
            out={k[len(pref):]:w for k,w in row.items() if k.startswith(pref)}
            if typ!='M2':
                out['fdr']=row[pref+'fdr'] if loc==T and gene==G else (row[pref+'window_fdr'] if loc==T else row[pref+'trio_fdr'])
                family='organ_all_nonoverlap' if loc==T and gene==G else ('organ_all_cis' if loc==T else 'organ_three_named_pairs')
            else:family='organ_all_estimable_shared_host_M2'
            if out['status']=='ok':
                out['ci_low'],out['ci_high'],out['bootstrap_valid']=boot(xv,yv,m.days.to_numpy(),gm[gi[H],mi],typ,20261211+1000*oc+100*ic+int(typ[1]))
            out.update(cohort=cohort,organ=org,relation=('CSNK2A1–TBC1D20' if loc=='host_as_x' else ('ERV–TBC1D20' if gene==G else 'ERV–CSNK2A1')),model=typ,
                       fdr_family=family,ci_method='paired_row_bootstrap_1999',n_ages=m.days.nunique(),design_condition=out.get('design_condition',1.),design_max_vif=out.get('design_max_vif',1.))
            target.append(out)
    if ic==1:
        a=m[['sample_id','organ','sex','days','age','individual_known','phase','donor_id','run_batch']].copy()
        a['ERV']=em[ei[T],mi];a['CSNK2A1']=gm[gi[H],mi];a['TBC1D20']=gm[gi[G],mi];samples.append(a)
    print(org,cohort,n,'M2 stable',z.M2_rho.count(),flush=True)
allrows=pd.concat(allrows,ignore_index=True)
save(allrows,'all_adjusted_nonoverlapping_pairs.tsv')
diag=['cohort','organ','locus_id','gene_id','shared_host_ids','n_ages']+[k for k in allrows if any(k.startswith(a) for a in ['M0_','M1_','M2_']) and any(s in k for s in ['_n','_df','status','residual','vif','condition','nonmodal'])]
save(allrows[diag],'model_diagnostics.tsv')
target=pd.DataFrame(target)
for field,fn in [('delta_rho',lambda a:a.diff()),('delta_abs_rho',lambda a:a.abs().diff()),('sign_flip',lambda a:(a*a.shift()<0).where(a.shift().notna()))]:
    target[field]=target.groupby(['cohort','organ','relation']).rho.transform(fn)
save(target,'chr20_three_variable_associations.tsv')
save(pd.concat(sens,ignore_index=True),'audit/shared_host_sensitivity.tsv.gz')
save(pd.DataFrame(design_log),'audit/sensitivity_design.tsv')
save(pd.concat(samples),'figures/source_data/B_sample_TPM.tsv')
save(pd.DataFrame(legacy,columns=['organ','statistic','window_pairs','finite','max_abs_difference']),'audit/legacy_reproduction.tsv')

