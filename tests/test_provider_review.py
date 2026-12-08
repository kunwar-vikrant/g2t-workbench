import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import zipfile

from g2t.provider_review.review import environment,feature_row,inventory,response,source_rows
from g2t.independent.core import file_hash


def raw(**extra):
    return {'Dataset':'Muller-HiTIDE-test','PatientID':'Muller-HiTIDE-test_Patient1',
            'MT_pep_x':'ACDEFGHIK','MT_pep_y':'ACDEFGHIK','WT_pep_y':'ACDEFGHIL',
            'HLA_type_y':'HLA-A*02:01','%Rank_EL':'0.5','%Rank_BA':'1.1','VALIDATED':'1',**extra}


class ProviderReviewTests(unittest.TestCase):
    def test_experimental_negatives_and_unknowns_remain_distinct(self):
        self.assertIs(response('0'),False);self.assertIs(response('1'),True);self.assertIsNone(response('-1'))
        for value in ['NA','nan','1.0','negative','']:
            with self.assertRaises(ValueError):response(value)

    def test_feature_only_adapter_does_not_use_assay_label(self):
        spec={'member':'folder/a.tsv.validation','name':'a.tsv.validation','cohort':'Muller-HiTIDE-test'}
        a=feature_row(spec,2,raw());b=feature_row(spec,2,raw(VALIDATED='0'))
        self.assertEqual(a,b);self.assertIsNone(a['label'])

    def test_unscorable_records_are_visible_and_hla_is_not_coerced(self):
        spec={'member':'a','name':'a','cohort':'Muller-HiTIDE-test'}
        row=feature_row(spec,2,raw(HLA_type_y='DLA-88*001:04'))
        self.assertFalse(row['eligible']);self.assertEqual(row['molecule'],'DLA-88*001:04')
        row=feature_row(spec,2,raw(MT_pep_y='X'*14))
        self.assertFalse(row['eligible']);self.assertEqual(row['peptide'],'X'*14)

    def test_yaml_is_parsed_as_dependency_text_never_executed(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'env.yml';marker=Path(directory)/'executed'
            p.write_text('dependencies:\n  - python=3.10.2=build\n  - mhcflurry=2.1.4=build\n  - !!python/object/apply:os.system ["touch '+str(marker)+'"]\n')
            with patch('g2t.provider_review.review.ENV_SHA',file_hash(p)):result=environment(p)
            self.assertEqual(result['selected_pins']['mhcflurry'],'2.1.4=build')
            self.assertFalse(marker.exists());self.assertFalse(result['uploaded_material_executed'])

    def test_archive_rejects_paths_and_code_without_extraction(self):
        for name in ['../escape.tsv.validation','folder/run.py']:
            with tempfile.TemporaryDirectory() as directory:
                p=Path(directory)/'a.zip'
                with zipfile.ZipFile(p,'w') as z:z.writestr(name,'not executed')
                with patch('g2t.provider_review.review.ARCHIVE_SHA',file_hash(p)):
                    with self.assertRaises(ValueError):inventory(p)

    def test_patient_file_identity_is_checked(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'a.zip'
            name='Muller-HiTIDE-test_Patient1_features_from_pmhcs.tsv.validation'
            data=raw(PatientID='Muller-HiTIDE-test_Patient2');header=list(data)
            with zipfile.ZipFile(p,'w') as z:z.writestr(name,'\t'.join(header)+'\n'+'\t'.join(data[k] for k in header)+'\n')
            with self.assertRaises(ValueError):list(source_rows(p,[{'member':name,'name':name,'cohort':'Muller-HiTIDE-test'}]))


if __name__=='__main__':unittest.main()
