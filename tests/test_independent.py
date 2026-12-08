import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from g2t.independent.core import (binding_label, canonical_hla, metrics, sequence_clusters,
                                  sequence_features, validate_identity, validate_join)
from g2t.independent.human import (TEST, TEST_FEATURES, features_only, fit, predict, purge, table)


def row(record="r1", peptide="ACDEFGHIK", **extra):
    return {"record_id":record, "species":"human", "endpoint":"t_cell_recognition",
            "molecule":"HLA-A*02:01", "peptide":peptide, **extra}


class IndependentTests(unittest.TestCase):
    def test_species_and_molecule_cannot_be_coerced(self):
        self.assertEqual(canonical_hla("HLA-A02:01"), "HLA-A*02:01")
        with self.assertRaises(ValueError):
            canonical_hla("DLA-88*001:04")
        with self.assertRaises(ValueError):
            validate_identity(row(species="canine"))
        with self.assertRaises(ValueError):
            sequence_features(row(species="canine",molecule="DLA-88*001:04"),[])

    def test_weak_binding_is_not_nonbinding(self):
        self.assertTrue(binding_label("+-","dla_binding"))
        self.assertFalse(binding_label("+-","stable_dla_complex"))
        for category in ("++","+-","--"):
            with self.assertRaises(ValueError):
                binding_label(category,"t_cell_recognition")
        with self.assertRaises(ValueError):
            binding_label("unknown","dla_binding")

    def test_features_ignore_labels_and_unmeasured_genomics(self):
        a=row(label=True,expression=10,vaf=.8)
        b=row(label=False,expression=None,vaf=None)
        self.assertEqual(sequence_features(a,[a["molecule"]]),sequence_features(b,[a["molecule"]]))

    def test_source_index_column_must_be_explicit(self):
        source=b'HLA_allele\tMut_peptide\n1\tHLA-A02:01\tACDEFGHIK\n'
        self.assertEqual(table(source,indexed=True)[0][1]["HLA_allele"],"HLA-A02:01")
        with self.assertRaises(ValueError):
            table(source)
        with self.assertRaises(ValueError):
            table(source.replace(b'1\t',b'x\t'),indexed=True)

    def test_cedar_raw_feature_identity_check_is_not_positional_guess(self):
        raw=b'HLA_allele\tNorm_peptide\tMut_peptide\tresponse\n1\tHLA-A02:01\tACDEFGHIA\tACDEFGHIK\t1\n'
        feat=b'HLA_allele\tNorm_peptide\tMut_peptide\tRankEL_4.1\nHLA-A02:01\tACDEFGHIA\tACDEFGHIK\t0.5\n'
        members={TEST:raw,TEST_FEATURES:feat}
        actual=features_only(members)
        self.assertEqual(actual,features_only({TEST:raw.replace(b'\t1\n',b'\t0\n'),TEST_FEATURES:feat}))
        with self.assertRaises(ValueError):
            features_only({TEST:raw,TEST_FEATURES:feat.replace(b'ACDEFGHIK',b'ACDEFGHIL')})

    def test_overlap_purges_training_only_for_all_four_modes(self):
        reference=[row(peptide="ACDEFGHIK")]
        train=[row("exact"),row("sub","ACDEFGHVK"),row("indel","ACDEFGHIKL"),
               row("il","ACDEFGHLK"),row("clean","YYYYYYYYY")]
        kept,audit=purge(train,reference)
        self.assertEqual([r["record_id"] for r in kept],["clean"])
        self.assertEqual(audit["excluded_rows"],4)
        self.assertEqual(len(reference),1)

    def test_unknown_outcomes_are_never_negative(self):
        predictions=[row("a",score=.9),row("b",score=.2),row("c",score=.7)]
        outcomes=[row("a",label=True),row("b",label=False),row("c",label=None)]
        m=metrics(validate_join(predictions,outcomes))
        self.assertEqual((m["rows"],m["positives"],m["unknown_rows"]),(2,1,1))
        self.assertEqual(m["auroc"],1)
        with self.assertRaises(ValueError):
            validate_join(predictions,[{**r,"label":0} for r in outcomes])

    def test_join_requires_exact_species_endpoint_peptide_and_ids(self):
        for field,value in (("peptide","YYYYYYYYY"),("molecule","HLA-B*07:02"),
                            ("endpoint","dla_binding"),("record_id","other")):
            with self.assertRaises(ValueError):
                validate_join([row(score=.5)],[row(label=True,**{field:value})])
        with self.assertRaises(ValueError):
            validate_join([row(score=float('nan'))],[row(label=True)])
        with self.assertRaises(ValueError):
            validate_join([row(score=.5),row(score=.5)],[row(label=True)])

    def test_family_clusters_capture_transitive_similarity(self):
        rows=[row("a","ACDEFGHIK"),row("b","ACDEFGHLK"),row("c","ACDEFGHL"),row("d","YYYYYYYYY")]
        labels=sequence_clusters(rows)
        self.assertEqual(labels[0],labels[1])
        self.assertEqual(labels[1],labels[2])
        self.assertNotEqual(labels[2],labels[3])

    def test_training_only_preprocessing_and_transparent_replay(self):
        import numpy as np
        from scipy.special import expit
        training=[row(str(i),"ACDEFGHIK" if i%2 else "YYYYYYYYY",label=bool(i%2),patient=f'p{i}') for i in range(8)]
        model=fit(training)
        before=copy.deepcopy(model)
        target=[row("t","WWWWWWWWW",molecule="HLA-C*12:03")]
        p=predict(model,target)[0]
        self.assertEqual(model,before)
        x=np.asarray(sequence_features(target[0],model["alleles"]))
        expected=expit(sum((x-model["mean"])/model["scale"]*model["coef"])+model["intercept"])
        self.assertAlmostEqual(p,float(expected),places=14)

    def test_source_and_code_changes_block_outcome_access(self):
        from g2t.independent.core import file_hash
        from g2t.independent.human import evaluate
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);source=root/'source';source.write_bytes(b'archive')
            (root/'freeze.json').write_text(json.dumps({"code_hash":"wrong","archive_sha256":file_hash(source),"files":{}}))
            with self.assertRaises(ValueError):evaluate(source,root)
            self.assertFalse((root/'outcome_access.json').exists())

    def test_canine_transcription_preserves_duplicate_short_names(self):
        from g2t.independent.canine import TABLE
        self.assertEqual(len(TABLE),18)
        self.assertEqual(sum(s=='++' for _,_,s in TABLE),12)
        self.assertEqual(sum(s=='+-' for _,_,s in TABLE),2)
        self.assertEqual(len({p for _,p,_ in TABLE}),18)
        self.assertEqual(sum(name=='TSV9' for name,_,_ in TABLE),2)


if __name__ == "__main__":unittest.main()
