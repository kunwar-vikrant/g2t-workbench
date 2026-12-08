import importlib.util
from pathlib import Path
import unittest
import copy
import numpy as np

spec=importlib.util.spec_from_file_location('assay_ranker',Path(__file__).parents[1]/'scripts/train_assay_ranker.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)


class AssayRankerTests(unittest.TestCase):
    def test_missing_measurements_have_fitted_indicators(self):
        x=module.inputs('ACDEFGHIK','NA',None,.5,None)
        self.assertTrue(np.isnan(x[0]));self.assertTrue(np.isnan(x[2]));self.assertTrue(np.isnan(x[5]))
        rows=[{'x':x,'species':'human'},{'x':[0,0,0,9,.2,0],'species':'human'}]
        matrix,medians=module.matrix(rows,kind='bio_lr')
        self.assertTrue(np.isfinite(matrix).all());self.assertEqual(matrix[0,-6],1)

    def test_numeric_export_replays_without_test_preprocessing_fit(self):
        rows=[{'x':[float(i%3),float(i%5),float(i%7),9,.3,0.1],
               'label':bool(i%2),'species':'human'} for i in range(100)]
        for kind in module.KINDS:
            model=module.fit(rows,kind);before=copy.deepcopy(model)
            p=module.predict(model,[{'x':[None,100,200,12,.9,None],'species':'human'}])[0]
            self.assertGreaterEqual(p,0);self.assertLessEqual(p,1);self.assertEqual(before,model)

    def test_human_model_does_not_accept_canine_rows(self):
        with self.assertRaises(ValueError):module.matrix([{'species':'canine','x':[0]*6}],kind='bio_lr')

    def test_training_sequence_purge_preserves_reference(self):
        rows=[{'peptide':'ACDEFGHIK'},{'peptide':'ACDEFGHLK'},{'peptide':'YYYYYYYYY'}]
        reference=[{'peptide':'ACDEFGHIK'}]
        kept,n=module.purge(rows,reference)
        self.assertEqual([r['peptide'] for r in kept],['YYYYYYYYY']);self.assertEqual(n,2);self.assertEqual(len(reference),1)


if __name__=='__main__':unittest.main()
