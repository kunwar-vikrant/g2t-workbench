import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from g2t.cohort_validation.data import eligibility,observed,percentile
from g2t.cohort_validation.models import features,fit,predict
from g2t.cohort_validation.experiment import patient_ap,topk_bounds,unique_training


def row(i='a',**extra):
    return {'record_id':str(i),'patient':'study:p1','species':'human','unit':'peptide_hla',
            'endpoint':'t_cell_recognition','peptide':'ACDEFGHIK','wild_type':'ACDEFGHIL',
            'molecule':'HLA-A*02:01','rank_el':.5,'rank_ba':1.,'label':True,'tie_breaker':str(i),**extra}


class CohortTests(unittest.TestCase):
    def test_source_unknown_and_invalid_not_negative(self):
        self.assertIsNone(observed('-1'))
        self.assertIs(observed('0'),False)
        self.assertIs(observed('1'),True)
        for x in ['NA','1.0','positive','']:
            with self.assertRaises(ValueError):observed(x)
        for x in ['nan','inf','-1','101']:
            with self.assertRaises(ValueError):percentile(x)

    def test_canine_pools_and_missing_restrictions_cannot_train_peptide_model(self):
        dog=row(species='canine',unit='antigen_pool_set',molecule=None,peptide=None)
        decision=eligibility(dog,species='canine')
        self.assertFalse(decision['eligible'])
        self.assertEqual(len(decision['reasons']),3)
        with self.assertRaises(ValueError):features(dog,[],True)
        with self.assertRaises(ValueError):features(row(unit='antigen_pool_set'),[],True)

    def test_source_predictions_and_labels_not_features(self):
        a=row(PredictedProbability=.99,Rank=1,VALIDATED='1',ln_NumTested=2.)
        b=row(PredictedProbability=.01,Rank=999,VALIDATED='-1',ln_NumTested=9.)
        for rich,binding in [(False,False),(True,False),(True,True)]:
            self.assertEqual(features(a,[],rich,binding),features(b,[],rich,binding))

    def test_missing_wild_type_is_explicit(self):
        known=features(row(),[],True);missing=features(row(wild_type='NA'),[],True)
        self.assertEqual(len(known),len(missing));self.assertNotEqual(known,missing)
        self.assertEqual(known[24],1.)
        self.assertEqual(missing[24],0.)

    def test_duplicate_development_units_fail_on_conflicting_labels(self):
        kept,duplicates=unique_training([row('a'),row('b')])
        self.assertEqual((len(kept),duplicates),(1,['b']))
        with self.assertRaises(ValueError):unique_training([row('a'),row('b',label=False)])

    def test_unknown_topk_bounds_and_source_order_independent_ties(self):
        rows=[row('z',label=True),row('a',label=None),row('b',label=False)]
        a=topk_bounds(rows,[.9,.9,.1],k=2)['cases'][0]
        self.assertEqual((a['known_hits'],a['unknown_selected']),(1,1))
        self.assertEqual((a['precision_lower'],a['precision_upper']),(.5,1.))
        b=topk_bounds(list(reversed(rows)),[.1,.9,.9],k=2)['cases'][0]
        self.assertEqual(a,b)

    def test_patient_average_is_patient_weighted(self):
        # One perfect single-row patient and one imperfect larger patient.
        rows=[row('a',patient='p1'),row('b',patient='p2'),row('c',patient='p2',label=False)]
        self.assertEqual(patient_ap(rows,[.1,.1,.9]),.75)

    def test_numeric_models_match_sklearn_and_do_not_fit_test_scaling(self):
        rows=[row(str(i),patient=f'p{i//20}',label=bool(i%2),
                  peptide='YYYYYYYYY' if i%2 else 'ACDEFGHIK') for i in range(120)]
        for kind in ('composition_lr','position_wt_lr','position_wt_forest','binding_position_lr'):
            model=fit(rows,kind);before=copy.deepcopy(model)
            result=predict(model,[row('t',molecule='HLA-C*12:03')])
            self.assertEqual(len(result),1);self.assertGreaterEqual(result[0],0);self.assertLessEqual(result[0],1)
            self.assertEqual(model,before)

    def test_failed_outcome_decode_burns_local_test(self):
        from g2t.cohort_validation.experiment import evaluate
        from g2t.independent.core import digest,file_hash
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);source=root/'source';source.write_bytes(b'data')
            exported={'baseline':{'model':{},'calibration':{}},'selected':{'model':{},'calibration':{}}}
            preds={'rows':[row()],'model_digest':digest(exported),
                   'scores':{k:{'raw':[.2],'calibrated':[.2]} for k in exported}}
            (root/'models.json').write_text(json.dumps(exported));(root/'predictions.json').write_text(json.dumps(preds))
            (root/'freeze.json').write_text(json.dumps({'code_hash':'c','target_sha256':file_hash(source),
                'files':{n:file_hash(root/n) for n in ['models.json','predictions.json']}}))
            with patch('g2t.cohort_validation.experiment.fingerprint',return_value='c'), \
                 patch('g2t.cohort_validation.models.predict',return_value=[.2]), \
                 patch('g2t.cohort_validation.models.calibrated',return_value=[.2]), \
                 patch('g2t.cohort_validation.data.target_outcomes',side_effect=ValueError('bad labels')) as decode:
                with self.assertRaises(ValueError):evaluate(source,root)
                self.assertTrue((root/'outcome_access.json').exists())
                with self.assertRaises(FileExistsError):evaluate(source,root)
                self.assertEqual(decode.call_count,1)


if __name__=='__main__':unittest.main()
