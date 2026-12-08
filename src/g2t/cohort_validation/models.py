"""Sequence and binding-feature models with numeric exports; no downloaded weights."""
from __future__ import annotations
from collections import Counter
import math

from ..independent.core import AA


def features(row, alleles, rich, binding=False):
    if row.get('species')!='human' or row.get('endpoint')!='t_cell_recognition':
        raise ValueError('human peptide model requires matching species and endpoint')
    if row.get('unit','peptide_hla')!='peptide_hla':
        raise ValueError('antigen-pool labels cannot score peptide candidates')
    p=row['peptide'];h=row['molecule']
    if not 8<=len(p)<=12 or set(p)-set(AA):raise ValueError('unsupported peptide')
    x=[len(p)]+[p.count(a)/len(p) for a in AA]
    x += [float(h.startswith('HLA-'+a)) for a in 'ABC']+[float(h==a) for a in alleles]
    if not rich:return x
    w=row.get('wild_type','');valid=len(w)==len(p) and not set(w)-set(AA)
    x += [float(valid)]
    x += [w.count(a)/len(w) if valid else 0 for a in AA]
    x += [(p.count(a)-w.count(a))/len(p) if valid else 0 for a in AA]
    for pos in (0,1,2,-3,-2,-1):
        x += [float(p[pos]==a) for a in AA]
    changes=[i for i,(a,b) in enumerate(zip(p,w)) if a!=b] if valid else []
    x += [len(changes)/len(p),float(any(i in {1,len(p)-1} for i in changes)),
          float(any(i not in {1,len(p)-1} for i in changes))]
    for alphabet in ('AVILMFWYC','FWY','KRH','DE','STNQ','GP'):
        x += [sum(a in alphabet for a in p)/len(p),
              sum(a in alphabet for a in w)/len(w) if valid else 0]
    if binding:
        for key in ('rank_el','rank_ba'):
            value=row[key]
            if not math.isfinite(value) or not 0<=value<=100:raise ValueError('invalid percentile feature')
            x += [math.log1p(value),math.log1p(value)**2]
    return x


def fit(rows, kind):
    import numpy as np
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import LogisticRegression
    from sklearn.ensemble import RandomForestClassifier
    if kind not in {'composition_lr','position_wt_lr','position_wt_forest','binding_position_lr'}:raise ValueError('unknown model kind')
    alleles=sorted({r['molecule'] for r in rows});rich=kind!='composition_lr'
    binding=kind=='binding_position_lr'
    x=np.asarray([features(r,alleles,rich,binding) for r in rows]);y=np.asarray([r['label'] for r in rows],dtype=int)
    if len(set(y))!=2:raise ValueError('need both training classes')
    artifact={'kind':kind,'alleles':alleles,'rich':rich,'binding':binding,'training_prevalence':float(y.mean()),'n_features':x.shape[1]}
    if kind.endswith('_lr'):
        import warnings
        from sklearn.exceptions import ConvergenceWarning
        pre=StandardScaler().fit(x)
        model=LogisticRegression(C=.1,max_iter=2500,random_state=9023)
        with warnings.catch_warnings():
            warnings.simplefilter('error',ConvergenceWarning)
            model.fit(pre.transform(x),y)
        artifact.update(mean=pre.mean_.tolist(),scale=pre.scale_.tolist(),coef=model.coef_[0].tolist(),intercept=float(model.intercept_[0]))
    else:
        model=RandomForestClassifier(n_estimators=160,max_depth=6,min_samples_leaf=30,max_features=.5,
                                     random_state=9023,n_jobs=2,bootstrap=True).fit(x,y)
        artifact['trees']=[{'feature':t.tree_.feature.tolist(),'threshold':t.tree_.threshold.tolist(),
                            'left':t.tree_.children_left.tolist(),'right':t.tree_.children_right.tolist(),
                            'probability':(t.tree_.value[:,0,1]/t.tree_.value[:,0,:].sum(axis=1)).tolist()}
                           for t in model.estimators_]
    # Independently compare the numeric export with sklearn before publishing it.
    check=predict(artifact,rows)
    expected=model.predict_proba(pre.transform(x) if kind.endswith('_lr') else x)[:,1]
    if not np.allclose(check,expected,atol=1e-12,rtol=0):raise ValueError('numeric model export differs from sklearn')
    return artifact


def predict(model, rows):
    import numpy as np
    from scipy.special import expit
    x=np.asarray([features(r,model['alleles'],model['rich'],model.get('binding',False)) for r in rows])
    if model['kind'].endswith('_lr'):
        return expit(((x-model['mean'])/model['scale']) @ np.asarray(model['coef'])+model['intercept']).tolist()
    x=x.astype(np.float32)  # sklearn trees evaluate float32 feature inputs.
    result=np.zeros(len(rows))
    for tree in model['trees']:
        feature=np.asarray(tree['feature']);threshold=np.asarray(tree['threshold'])
        left=np.asarray(tree['left']);right=np.asarray(tree['right']);nodes=np.zeros(len(rows),dtype=int)
        active=np.arange(len(rows))
        while len(active):
            leaf=left[nodes[active]]<0
            active=active[~leaf]
            if not len(active):break
            idx=nodes[active]
            nodes[active]=np.where(x[active,feature[idx]]<=threshold[idx],left[idx],right[idx])
        result+=np.asarray(tree['probability'])[nodes]
    return (result/len(model['trees'])).tolist()


def calibrate(model, rows):
    import numpy as np
    from sklearn.linear_model import LogisticRegression
    p=np.clip(predict(model,rows),1e-8,1-1e-8)
    y=[r['label'] for r in rows]
    if len(set(y))!=2:return {'slope':1.,'intercept':0.,'status':'unfitted: calibration patients contain one class'}
    fit=LogisticRegression(C=1.,max_iter=2000).fit(np.log(p/(1-p)).reshape(-1,1),y)
    return {'slope':float(fit.coef_[0,0]),'intercept':float(fit.intercept_[0]),
            'status':'Platt scaling fitted on separate development patients; does not establish external calibration'}


def calibrated(model,calibration,rows):
    import numpy as np
    from scipy.special import expit
    p=np.clip(predict(model,rows),1e-8,1-1e-8)
    return expit(np.log(p/(1-p))*calibration['slope']+calibration['intercept']).tolist()
