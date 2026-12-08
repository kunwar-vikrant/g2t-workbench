"""Small, constrained numeric models for development; no clinical probabilities."""
import warnings
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
import train_assay_ranker as legacy

SPECS=[{'name':'el_baseline','indices':[0],'C':.1,'legacy':True}]+[
    {'name':name+'_C'+str(c),'indices':indices,'C':c,'legacy':False}
    for name,indices in [('el_ba',[0,1]),('el_expression',[0,2]),('el_ba_expression',[0,1,2]),
                         ('el_ba_expression_bounded_mutation',[0,1,2,5])]
    for c in [.01,.1]]

def checked(rows):
    if not rows or any(r.get('species')!='human' for r in rows):raise ValueError('human research rows required')
    x=np.asarray([r['x'] for r in rows],float)
    if x.ndim!=2 or x.shape[1]!=6 or np.isinf(x).any():raise ValueError('expected six finite-or-missing inputs')
    return x

def transform(artifact,rows):
    x=checked(rows)[:,artifact['indices']]
    missing=np.isnan(x).astype(float)
    x=np.where(np.isnan(x),artifact['medians'],x)
    x=np.clip(x,artifact['lower'],artifact['upper'])
    return np.column_stack([x,missing])

def objective(theta,z,y,penalty):
    eta=z@theta[:-1]+theta[-1]
    loss=float(np.mean(np.logaddexp(0,eta)-y*eta)+penalty*np.dot(theta[:-1],theta[:-1])/2)
    residual=expit(eta)-y
    grad=np.r_[z.T@residual/len(y)+penalty*theta[:-1],residual.mean()]
    return loss,grad

def fit(spec,rows):
    x=checked(rows);y=np.asarray([r['label'] for r in rows],float)
    if not set(y)=={0.,1.}:raise ValueError('both experimental classes required')
    if spec['legacy']:
        return {'kind':'legacy_el_only','model':legacy.fit(rows,'el_only_lr'),'spec':spec}
    indices=spec['indices'];selected=x[:,indices];medians=[];lower=[];upper=[]
    for j,index in enumerate(indices):
        v=selected[:,j];v=v[np.isfinite(v)]
        medians.append(float(np.median(v)) if len(v) else 0.)
        # Preserve binding-rank resolution; bound other effects within training support.
        q=[0,1] if index in [0,1] else [.01,.99]
        lo,hi=np.quantile(v,q) if len(v) else [0.,0.]
        lower.append(float(lo));upper.append(float(hi))
    artifact={'kind':'bounded_monotone_lr','species':'human','endpoint':'experimental_peptide_hla_assay',
        'spec':spec,'indices':indices,'medians':medians,'lower':lower,'upper':upper,
        'training_rows':len(rows),'training_positives':int(y.sum()),'probability_scope':'uncalibrated research score'}
    z=transform(artifact,rows);mean=z.mean(axis=0);scale=z.std(axis=0);scale[scale<1e-14]=1;z=(z-mean)/scale
    bounds=[(None,0) if index in [0,1] else (0,None) for index in indices]+[(None,None)]*len(indices)+[(None,None)]
    initial=np.zeros(z.shape[1]+1);initial[-1]=np.log(y.mean()/(1-y.mean()))
    fitted=minimize(objective,initial,args=(z,y,1/(spec['C']*len(y))),jac=True,method='L-BFGS-B',bounds=bounds,
        options={'maxiter':1000,'gtol':1e-9,'ftol':1e-12})
    if not fitted.success:raise ValueError('constrained optimizer failed: '+str(fitted.message))
    artifact.update(mean=mean.tolist(),scale=scale.tolist(),coef=fitted.x[:-1].tolist(),intercept=float(fitted.x[-1]),
        optimizer={'success':True,'iterations':int(fitted.nit),'objective':float(fitted.fun)})
    if not np.allclose(predict(artifact,rows),expit(z@fitted.x[:-1]+fitted.x[-1]),rtol=0,atol=1e-12):
        raise ValueError('numeric model export mismatch')
    return artifact

def predict(artifact,rows):
    checked(rows)
    if artifact['kind']=='legacy_el_only':return np.asarray(legacy.predict(artifact['model'],rows))
    if artifact['kind']!='bounded_monotone_lr':raise ValueError('unreviewed model')
    z=(transform(artifact,rows)-artifact['mean'])/artifact['scale']
    return expit(z@np.asarray(artifact['coef'])+artifact['intercept'])

def calibrate(model,rows):
    y=np.asarray([r['label'] for r in rows],int)
    if set(y)!={0,1}:raise ValueError('both calibration classes required')
    p=np.clip(predict(model,rows),1e-10,1-1e-10)
    with warnings.catch_warnings():
        warnings.simplefilter('error',ConvergenceWarning)
        a=LogisticRegression(C=1.,max_iter=2000).fit(np.log(p/(1-p)).reshape(-1,1),y)
    if a.coef_[0,0]<=0:raise ValueError('calibration reverses ranking; do not export')
    return {'slope':float(a.coef_[0,0]),'intercept':float(a.intercept_[0]),
        'scope':'NCI calibration patients only; transportability unestablished'}

def calibrated(model,cal,rows):
    p=np.clip(predict(model,rows),1e-10,1-1e-10)
    return expit(np.log(p/(1-p))*cal['slope']+cal['intercept'])
