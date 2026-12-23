#!/usr/bin/env python3
"""Strict standalone verifier for the additive human iris BACE expression dossier.

This module never imports the generator. It hashes every preserved raw artifact
against pinned external-manifest digests, reparses all aggregate CSV/JSON tables,
independently recomputes exact metrics, donor ranges, population counts and
zero-detection rows, checks limitations and the no-clinical-claims boundary,
rederives the report and provenance, validates public documentation, and requires
an external receipt SHA-256 on the CLI.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RAW = REPO_ROOT / "analysis" / "bace-human-iris-expression-raw-2026-12-17"
DEFAULT_DOSSIER = REPO_ROOT / "analysis" / "bace-human-iris-expression-run-2026-12-17"
WORKFLOW = ".github/workflows/bace-human-iris-expression.yml"
BASE_COMMIT = "ad691a189db3b41de5e232889cb6ba9983837065"
BRANCH = "wave15-expanded-donor-modeling-2026-12-16"  # SECRETS-GUARD-IGNORE: public wave branch label
PACKET = "bace-human-iris-expression-2026-12-17"
STATUS = "HUMAN_IRIS_EXPRESSION_AUDIT_COMPLETE_NO_CLINICAL_CLAIMS"
DATE = "2026-12-17"
EXTERNAL_ROOT = "/tmp/bace-iris-expression-2026-12-17"
HEX64 = re.compile(r"^[0-9a-f]{64}$")

GENES = ["BACE2", "BACE1", "PMEL", "MITF", "TYR", "TYRP1", "DCT", "MLANA",
         "RAB27A", "SLC24A5", "SLC45A2", "OCA2"]
FEATURE_MAPPING = {
    "BACE1": "ENSG00000186318", "BACE2": "ENSG00000182240", "DCT": "ENSG00000080166",
    "MITF": "ENSG00000187098", "MLANA": "ENSG00000120215", "OCA2": "ENSG00000104044",
    "PMEL": "ENSG00000185664", "RAB27A": "ENSG00000069974", "SLC24A5": "ENSG00000188467",
    "SLC45A2": "ENSG00000164175", "TYR": "ENSG00000077498", "TYRP1": "ENSG00000107165",
}
DATASET_IDENTIFIERS = {
    "article_doi": "10.1038/s41467-025-65653-8",
    "article_pmcid": "PMC12660382",
    "cellxgene_collection": "63d03351-06be-478e-a0db-f7a653b6b19b",
    "cellxgene_iris_dataset": "9a281de7-cee5-4e80-8584-1929f46f152f",
    "cellxgene_iris_dataset_version": "172f5704-8ec1-4f79-bf2c-88fdd19338eb",
    "native_adult_bioproject": "PRJNA1265260",
    "native_adult_geo": "GSE297613",
}
SOURCE_URLS = {
    "cellxgene_collection": "https://cellxgene.cziscience.com/collections/63d03351-06be-478e-a0db-f7a653b6b19b",
    "cellxgene_collection_api": "https://api.cellxgene.cziscience.com/curation/v1/collections/63d03351-06be-478e-a0db-f7a653b6b19b",
    "europepmc_fulltext_xml": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML",
    "native_adult_article": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/",
    "native_adult_geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297613",
}
DOWNLOAD_PINS = {
    "cellxgene_iris_h5ad": {
        "relative_path": "downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad",
        "bytes": 704151872,
        "sha256": "dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c",
        "source_url": "https://datasets.cellxgene.cziscience.com/172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad",
    },
    "gse297613_combined_iris_rds": {
        "relative_path": "downloads/GSE297613_CombinedIris.rds",
        "bytes": 697502367,
        "sha256": "eb4fcbe742aa413250e2153e2ab2c6569b892dd6f9cb817c194d59f874d2c404",
        "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_CombinedIris.rds",
    },
    "gse297613_raw_tar": {
        "relative_path": "downloads/GSE297613_RAW.tar",
        "bytes": 327731200,
        "sha256": "2bb6eee7da899bfadfbd0dcede80419f58a823a343252ed46a95fe8c6728c490",
        "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297613/suppl/GSE297613_RAW.tar",
    },
}
POPULATION_COUNTS_CELLXGENE = {
    "Iris_APE": 9417, "Iris_Fibro": 11909, "Iris_PPE": 15583, "Iris_Sphincter": 1286,
    "Lymphocyte": 140, "Macrophage": 600, "Schwann": 619,
    "Uveal_Melanocyte": 17811, "Vasc_Endo": 57,
}
POPULATION_COUNTS_GEO = {
    "IrisMus": 125, "M-Str": 3803, "Marco": 81, "NM-Str": 536, "Vessel": 45,
}
DONOR_LABEL_CELL_COUNTS_CELLXGENE = {
    "pooled [sanes2022_Hu0216,sanes2022_Hu0218]": 11917,
    "pooled [sanes2022_Hu0220,sanes2022_Hu0235]": 13664,
    "sanes2022_Hu0216": 7898, "sanes2022_Hu0218": 2450,
    "sanes2022_Hu0220": 6821, "sanes2022_Hu0235": 14672,
}
EXPECTED_METRICS = {'normal_atlas_uveal_melanocyte': {'n_cells': 17811,
                                   'BACE2': {'n_detected': 11597,
                                             'detection_fraction': 0.6511144798158441,
                                             'mean_cp10k': 4.70994264705551,
                                             'mean_log1p_cp10k': 1.2156625542691428},
                                   'BACE1': {'n_detected': 1631,
                                             'detection_fraction': 0.09157262365953624,
                                             'mean_cp10k': 0.23620517795533008,
                                             'mean_log1p_cp10k': 0.11093378051614615},
                                   'PMEL': {'n_detected': 15020,
                                            'detection_fraction': 0.8432990848352142,
                                            'mean_cp10k': 19.581496013117626,
                                            'mean_log1p_cp10k': 2.373872129080807},
                                   'MITF': {'n_detected': 15526,
                                            'detection_fraction': 0.8717084947504351,
                                            'mean_cp10k': 21.062954645892447,
                                            'mean_log1p_cp10k': 2.332900019041756},
                                   'TYR': {'n_detected': 16613,
                                           'detection_fraction': 0.9327381954971646,
                                           'mean_cp10k': 22.64491466881149,
                                           'mean_log1p_cp10k': 2.8066957496996037},
                                   'TYRP1': {'n_detected': 11615,
                                             'detection_fraction': 0.6521250912357532,
                                             'mean_cp10k': 6.194232398550595,
                                             'mean_log1p_cp10k': 1.3351198694612378},
                                   'DCT': {'n_detected': 11276,
                                           'detection_fraction': 0.6330919094941329,
                                           'mean_cp10k': 5.522046209937151,
                                           'mean_log1p_cp10k': 1.1602216371943062},
                                   'MLANA': {'n_detected': 13950,
                                             'detection_fraction': 0.7832238504295098,
                                             'mean_cp10k': 6.891424571375799,
                                             'mean_log1p_cp10k': 1.6287940460255694},
                                   'RAB27A': {'n_detected': 12010,
                                              'detection_fraction': 0.6743023973948683,
                                              'mean_cp10k': 3.8446964900068172,
                                              'mean_log1p_cp10k': 1.1898261884109342},
                                   'SLC24A5': {'n_detected': 4584,
                                               'detection_fraction': 0.25736904160350343,
                                               'mean_cp10k': 0.8067284421743931,
                                               'mean_log1p_cp10k': 0.3414428884329699},
                                   'SLC45A2': {'n_detected': 3442,
                                               'detection_fraction': 0.19325136151816294,
                                               'mean_cp10k': 0.5791321021809908,
                                               'mean_log1p_cp10k': 0.2503773161057196},
                                   'OCA2': {'n_detected': 9736,
                                            'detection_fraction': 0.5466284880130257,
                                            'mean_cp10k': 8.058761385059029,
                                            'mean_log1p_cp10k': 1.3256889037390418}},
 'native_adult_m_str': {'n_cells': 3803,
                        'BACE2': {'n_detected': 1465,
                                  'detection_fraction': 0.38522219300552196,
                                  'mean_cp10k': 0.43518445755102025,
                                  'mean_log1p_cp10k': 0.2744217910822581},
                        'BACE1': {'n_detected': 529,
                                  'detection_fraction': 0.13910070996581647,
                                  'mean_cp10k': 0.12041379569182128,
                                  'mean_log1p_cp10k': 0.08377362653747657},
                        'PMEL': {'n_detected': 3775,
                                 'detection_fraction': 0.9926373915330002,
                                 'mean_cp10k': 49.42295596281547,
                                 'mean_log1p_cp10k': 3.6572959856085663},
                        'MITF': {'n_detected': 3087,
                                 'detection_fraction': 0.811727583486721,
                                 'mean_cp10k': 4.593767513865527,
                                 'mean_log1p_cp10k': 1.2767880101875024},
                        'TYR': {'n_detected': 3006,
                                'detection_fraction': 0.7904286089929004,
                                'mean_cp10k': 1.8000000321098328,
                                'mean_log1p_cp10k': 0.8675203672495607},
                        'TYRP1': {'n_detected': 3569,
                                  'detection_fraction': 0.9384696292400736,
                                  'mean_cp10k': 9.834938262566371,
                                  'mean_log1p_cp10k': 1.9815488246423572},
                        'DCT': {'n_detected': 1885,
                                'detection_fraction': 0.495661320010518,
                                'mean_cp10k': 2.4136997674882767,
                                'mean_log1p_cp10k': 0.5941417529312157},
                        'MLANA': {'n_detected': 3782,
                                  'detection_fraction': 0.9944780436497502,
                                  'mean_cp10k': 30.158294488610444,
                                  'mean_log1p_cp10k': 3.34205876829797},
                        'RAB27A': {'n_detected': 2650,
                                   'detection_fraction': 0.6968183013410465,
                                   'mean_cp10k': 1.1922444438947388,
                                   'mean_log1p_cp10k': 0.6514471246487628},
                        'SLC24A5': {'n_detected': 1391,
                                    'detection_fraction': 0.3657638706284512,
                                    'mean_cp10k': 0.3864650029712372,
                                    'mean_log1p_cp10k': 0.25244079685354714},
                        'SLC45A2': {'n_detected': 911,
                                    'detection_fraction': 0.2395477254798843,
                                    'mean_cp10k': 0.22381192668850808,
                                    'mean_log1p_cp10k': 0.1518311043940554},
                        'OCA2': {'n_detected': 170,
                                 'detection_fraction': 0.04470155140678412,
                                 'mean_cp10k': 0.03533853799361627,
                                 'mean_log1p_cp10k': 0.02524231376794594}}}

EXPECTED_DONOR_RANGES = {
    "normal_atlas_uveal_melanocyte": {
        "BACE1": {
            "detection_fraction_max": 0.1384180790960452,
            "detection_fraction_min": 0.06528018486424032,
            "detection_fraction_range": 0.07313789423180488,
            "donor_cell_counts": {
                "sanes2022_Hu0216": 2814, "sanes2022_Hu0218": 354,
                "sanes2022_Hu0220": 1731, "sanes2022_Hu0235": 4140,
            },
            "donors_with_any_detection": 4,
            "mean_log1p_cp10k_max": 0.15033811251543072,
            "mean_log1p_cp10k_min": 0.07177162912701401,
            "n_individual_donors": 4,
        },
        "BACE2": {
            "detection_fraction_max": 0.7062146892655368,
            "detection_fraction_min": 0.5931058990760484,
            "detection_fraction_range": 0.11310879018948838,
            "donor_cell_counts": {
                "sanes2022_Hu0216": 2814, "sanes2022_Hu0218": 354,
                "sanes2022_Hu0220": 1731, "sanes2022_Hu0235": 4140,
            },
            "donors_with_any_detection": 4,
            "mean_log1p_cp10k_max": 1.296004973923692,
            "mean_log1p_cp10k_min": 1.021779148536516,
            "n_individual_donors": 4,
        },
    },
    "native_adult_m_str": {
        "BACE1": {
            "detection_fraction_max": 0.19327731092436976,
            "detection_fraction_min": 0.12674142031940197,
            "detection_fraction_range": 0.06653589060496778,
            "donor_cell_counts": {
                "I91 (GSM8995753)": 2943, "I92 (GSM8995754)": 741, "I94 (GSM8995755)": 119,
            },
            "donors_with_any_detection": 3,
            "mean_log1p_cp10k_max": 0.10157670703541198,
            "mean_log1p_cp10k_min": 0.07925942314216775,
            "n_individual_donors": 3,
        },
        "BACE2": {
            "detection_fraction_max": 0.5425101214574899,
            "detection_fraction_min": 0.3421678559293238,
            "detection_fraction_range": 0.20034226552816609,
            "donor_cell_counts": {
                "I91 (GSM8995753)": 2943, "I92 (GSM8995754)": 741, "I94 (GSM8995755)": 119,
            },
            "donors_with_any_detection": 3,
            "mean_log1p_cp10k_max": 0.40008501385333495,
            "mean_log1p_cp10k_min": 0.23937419767926615,
            "n_individual_donors": 3,
        },
    },
}
EXPECTED_DONOR_HETEROGENEITY = {'normal_atlas_uveal_melanocyte': {'BACE2': {'n_individual_donors': 4,
                                             'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                   'sanes2022_Hu0218': 354,
                                                                   'sanes2022_Hu0220': 1731,
                                                                   'sanes2022_Hu0235': 4140},
                                             'donors_with_any_detection': 4,
                                             'detection_fraction_min': 0.5931058990760484,
                                             'detection_fraction_max': 0.7062146892655368,
                                             'detection_fraction_range': 0.11310879018948838,
                                             'mean_log1p_cp10k_min': 1.021779148536516,
                                             'mean_log1p_cp10k_max': 1.296004973923692},
                                   'BACE1': {'n_individual_donors': 4,
                                             'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                   'sanes2022_Hu0218': 354,
                                                                   'sanes2022_Hu0220': 1731,
                                                                   'sanes2022_Hu0235': 4140},
                                             'donors_with_any_detection': 4,
                                             'detection_fraction_min': 0.06528018486424032,
                                             'detection_fraction_max': 0.1384180790960452,
                                             'detection_fraction_range': 0.07313789423180488,
                                             'mean_log1p_cp10k_min': 0.07177162912701401,
                                             'mean_log1p_cp10k_max': 0.15033811251543072},
                                   'PMEL': {'n_individual_donors': 4,
                                            'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                  'sanes2022_Hu0218': 354,
                                                                  'sanes2022_Hu0220': 1731,
                                                                  'sanes2022_Hu0235': 4140},
                                            'donors_with_any_detection': 4,
                                            'detection_fraction_min': 0.7181947405828003,
                                            'detection_fraction_max': 0.97631426920855,
                                            'detection_fraction_range': 0.2581195286257497,
                                            'mean_log1p_cp10k_min': 1.7073693770220522,
                                            'mean_log1p_cp10k_max': 3.2195541343311738},
                                   'MITF': {'n_individual_donors': 4,
                                            'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                  'sanes2022_Hu0218': 354,
                                                                  'sanes2022_Hu0220': 1731,
                                                                  'sanes2022_Hu0235': 4140},
                                            'donors_with_any_detection': 4,
                                            'detection_fraction_min': 0.8041933191186923,
                                            'detection_fraction_max': 0.9599033816425121,
                                            'detection_fraction_range': 0.1557100625238198,
                                            'mean_log1p_cp10k_min': 1.68185887649287,
                                            'mean_log1p_cp10k_max': 3.3957961148674944},
                                   'TYR': {'n_individual_donors': 4,
                                           'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                 'sanes2022_Hu0218': 354,
                                                                 'sanes2022_Hu0220': 1731,
                                                                 'sanes2022_Hu0235': 4140},
                                           'donors_with_any_detection': 4,
                                           'detection_fraction_min': 0.845771144278607,
                                           'detection_fraction_max': 0.9815135759676488,
                                           'detection_fraction_range': 0.13574243168904176,
                                           'mean_log1p_cp10k_min': 2.1808168625903406,
                                           'mean_log1p_cp10k_max': 3.0925455895051694},
                                   'TYRP1': {'n_individual_donors': 4,
                                             'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                   'sanes2022_Hu0218': 354,
                                                                   'sanes2022_Hu0220': 1731,
                                                                   'sanes2022_Hu0235': 4140},
                                             'donors_with_any_detection': 4,
                                             'detection_fraction_min': 0.5167022032693674,
                                             'detection_fraction_max': 0.8134026574234546,
                                             'detection_fraction_range': 0.2967004541540872,
                                             'mean_log1p_cp10k_min': 0.9399691097214732,
                                             'mean_log1p_cp10k_max': 1.724884858749881},
                                   'DCT': {'n_individual_donors': 4,
                                           'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                 'sanes2022_Hu0218': 354,
                                                                 'sanes2022_Hu0220': 1731,
                                                                 'sanes2022_Hu0235': 4140},
                                           'donors_with_any_detection': 4,
                                           'detection_fraction_min': 0.5855072463768116,
                                           'detection_fraction_max': 0.8417099942229925,
                                           'detection_fraction_range': 0.2562027478461809,
                                           'mean_log1p_cp10k_min': 0.9842773964248345,
                                           'mean_log1p_cp10k_max': 1.6933612881700482},
                                   'MLANA': {'n_individual_donors': 4,
                                             'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                   'sanes2022_Hu0218': 354,
                                                                   'sanes2022_Hu0220': 1731,
                                                                   'sanes2022_Hu0235': 4140},
                                             'donors_with_any_detection': 4,
                                             'detection_fraction_min': 0.7270788912579957,
                                             'detection_fraction_max': 0.903523974581167,
                                             'detection_fraction_range': 0.17644508332317121,
                                             'mean_log1p_cp10k_min': 1.4555386595282847,
                                             'mean_log1p_cp10k_max': 2.001659193121873},
                                   'RAB27A': {'n_individual_donors': 4,
                                              'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                    'sanes2022_Hu0218': 354,
                                                                    'sanes2022_Hu0220': 1731,
                                                                    'sanes2022_Hu0235': 4140},
                                              'donors_with_any_detection': 4,
                                              'detection_fraction_min': 0.5917874396135265,
                                              'detection_fraction_max': 0.7627118644067796,
                                              'detection_fraction_range': 0.1709244247932531,
                                              'mean_log1p_cp10k_min': 1.0433882524655247,
                                              'mean_log1p_cp10k_max': 1.306091028402706},
                                   'SLC24A5': {'n_individual_donors': 4,
                                               'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                     'sanes2022_Hu0218': 354,
                                                                     'sanes2022_Hu0220': 1731,
                                                                     'sanes2022_Hu0235': 4140},
                                               'donors_with_any_detection': 4,
                                               'detection_fraction_min': 0.19541062801932368,
                                               'detection_fraction_max': 0.341998844598498,
                                               'detection_fraction_range': 0.1465882165791743,
                                               'mean_log1p_cp10k_min': 0.2695887050278385,
                                               'mean_log1p_cp10k_max': 0.44659433422449746},
                                   'SLC45A2': {'n_individual_donors': 4,
                                               'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                     'sanes2022_Hu0218': 354,
                                                                     'sanes2022_Hu0220': 1731,
                                                                     'sanes2022_Hu0235': 4140},
                                               'donors_with_any_detection': 4,
                                               'detection_fraction_min': 0.0867093105899076,
                                               'detection_fraction_max': 0.3292894280762565,
                                               'detection_fraction_range': 0.2425801174863489,
                                               'mean_log1p_cp10k_min': 0.10922774231103635,
                                               'mean_log1p_cp10k_max': 0.407001452146523},
                                   'OCA2': {'n_individual_donors': 4,
                                            'donor_cell_counts': {'sanes2022_Hu0216': 2814,
                                                                  'sanes2022_Hu0218': 354,
                                                                  'sanes2022_Hu0220': 1731,
                                                                  'sanes2022_Hu0235': 4140},
                                            'donors_with_any_detection': 4,
                                            'detection_fraction_min': 0.08137882018479034,
                                            'detection_fraction_max': 0.8333333333333334,
                                            'detection_fraction_range': 0.751954513148543,
                                            'mean_log1p_cp10k_min': 0.11180222235604985,
                                            'mean_log1p_cp10k_max': 2.223571816703165}},
 'native_adult_m_str': {'BACE2': {'n_individual_donors': 3,
                                  'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                        'I92 (GSM8995754)': 741,
                                                        'I94 (GSM8995755)': 119},
                                  'donors_with_any_detection': 3,
                                  'detection_fraction_min': 0.3421678559293238,
                                  'detection_fraction_max': 0.5425101214574899,
                                  'detection_fraction_range': 0.20034226552816609,
                                  'mean_log1p_cp10k_min': 0.23937419767926615,
                                  'mean_log1p_cp10k_max': 0.40008501385333495},
                        'BACE1': {'n_individual_donors': 3,
                                  'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                        'I92 (GSM8995754)': 741,
                                                        'I94 (GSM8995755)': 119},
                                  'donors_with_any_detection': 3,
                                  'detection_fraction_min': 0.12674142031940197,
                                  'detection_fraction_max': 0.19327731092436976,
                                  'detection_fraction_range': 0.06653589060496778,
                                  'mean_log1p_cp10k_min': 0.07925942314216775,
                                  'mean_log1p_cp10k_max': 0.10157670703541198},
                        'PMEL': {'n_individual_donors': 3,
                                 'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                       'I92 (GSM8995754)': 741,
                                                       'I94 (GSM8995755)': 119},
                                 'donors_with_any_detection': 3,
                                 'detection_fraction_min': 0.9921848453958546,
                                 'detection_fraction_max': 1.0,
                                 'detection_fraction_range': 0.007815154604145391,
                                 'mean_log1p_cp10k_min': 3.5135359052616266,
                                 'mean_log1p_cp10k_max': 4.168775654225445},
                        'MITF': {'n_individual_donors': 3,
                                 'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                       'I92 (GSM8995754)': 741,
                                                       'I94 (GSM8995755)': 119},
                                 'donors_with_any_detection': 3,
                                 'detection_fraction_min': 0.7787971457696228,
                                 'detection_fraction_max': 0.9495798319327731,
                                 'detection_fraction_range': 0.1707826861631503,
                                 'mean_log1p_cp10k_min': 1.1523634762787462,
                                 'mean_log1p_cp10k_max': 1.8874045125221235},
                        'TYR': {'n_individual_donors': 3,
                                'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                      'I92 (GSM8995754)': 741,
                                                      'I94 (GSM8995755)': 119},
                                'donors_with_any_detection': 3,
                                'detection_fraction_min': 0.7716615698267074,
                                'detection_fraction_max': 0.865546218487395,
                                'detection_fraction_range': 0.09388464866068758,
                                'mean_log1p_cp10k_min': 0.7998814412247244,
                                'mean_log1p_cp10k_max': 1.1691130544572519},
                        'TYRP1': {'n_individual_donors': 3,
                                  'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                        'I92 (GSM8995754)': 741,
                                                        'I94 (GSM8995755)': 119},
                                  'donors_with_any_detection': 3,
                                  'detection_fraction_min': 0.9252463472646959,
                                  'detection_fraction_max': 0.9878542510121457,
                                  'detection_fraction_range': 0.06260790374744984,
                                  'mean_log1p_cp10k_min': 1.7933328436563296,
                                  'mean_log1p_cp10k_max': 2.7109810363632096},
                        'DCT': {'n_individual_donors': 3,
                                'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                      'I92 (GSM8995754)': 741,
                                                      'I94 (GSM8995755)': 119},
                                'donors_with_any_detection': 3,
                                'detection_fraction_min': 0.4264356099218485,
                                'detection_fraction_max': 0.8907563025210085,
                                'detection_fraction_range': 0.46432069259916,
                                'mean_log1p_cp10k_min': 0.4264219037688253,
                                'mean_log1p_cp10k_max': 2.0983767611390722},
                        'MLANA': {'n_individual_donors': 3,
                                  'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                        'I92 (GSM8995754)': 741,
                                                        'I94 (GSM8995755)': 119},
                                  'donors_with_any_detection': 3,
                                  'detection_fraction_min': 0.9932523616734144,
                                  'detection_fraction_max': 1.0,
                                  'detection_fraction_range': 0.006747638326585648,
                                  'mean_log1p_cp10k_min': 3.1225160388275333,
                                  'mean_log1p_cp10k_max': 3.3979911303271195},
                        'RAB27A': {'n_individual_donors': 3,
                                   'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                         'I92 (GSM8995754)': 741,
                                                         'I94 (GSM8995755)': 119},
                                   'donors_with_any_detection': 3,
                                   'detection_fraction_min': 0.6619096160380564,
                                   'detection_fraction_max': 0.8313090418353576,
                                   'detection_fraction_range': 0.16939942579730116,
                                   'mean_log1p_cp10k_min': 0.5950666382973541,
                                   'mean_log1p_cp10k_max': 0.8688398373910369},
                        'SLC24A5': {'n_individual_donors': 3,
                                    'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                          'I92 (GSM8995754)': 741,
                                                          'I94 (GSM8995755)': 119},
                                    'donors_with_any_detection': 3,
                                    'detection_fraction_min': 0.32483860006795784,
                                    'detection_fraction_max': 0.5209176788124157,
                                    'detection_fraction_range': 0.19607907874445785,
                                    'mean_log1p_cp10k_min': 0.2201306508395748,
                                    'mean_log1p_cp10k_max': 0.37097527637447325},
                        'SLC45A2': {'n_individual_donors': 3,
                                    'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                          'I92 (GSM8995754)': 741,
                                                          'I94 (GSM8995755)': 119},
                                    'donors_with_any_detection': 3,
                                    'detection_fraction_min': 0.18484539585457016,
                                    'detection_fraction_max': 0.4358974358974359,
                                    'detection_fraction_range': 0.25105204004286574,
                                    'mean_log1p_cp10k_min': 0.11540954634406557,
                                    'mean_log1p_cp10k_max': 0.2797135943633576},
                        'OCA2': {'n_individual_donors': 3,
                                 'donor_cell_counts': {'I91 (GSM8995753)': 2943,
                                                       'I92 (GSM8995754)': 741,
                                                       'I94 (GSM8995755)': 119},
                                 'donors_with_any_detection': 3,
                                 'detection_fraction_min': 0.008403361344537815,
                                 'detection_fraction_max': 0.050628610261637785,
                                 'detection_fraction_range': 0.04222524891709997,
                                 'mean_log1p_cp10k_min': 0.002208841160624667,
                                 'mean_log1p_cp10k_max': 0.029265230499387205}}}

EXPECTED_LIMITATIONS = [
    "Detection means raw UMI count > 0. Non-detection includes sampling/dropout and does not demonstrate absence of biology.",
    "The atlas uses 10x 3' v3 single nuclei; GSE297613 uses 10x 3' v3 whole single cells. Donor composition, processing, depth, and feature universes differ, so cross-track values are not biological fold-changes.",
    "Transcript detection in an annotated population is not proof of cell-intrinsic expression: ambient RNA, doublets, pigment ingestion, and annotation error cannot be excluded from these matrices alone.",
    "No clump/melanophage-specific annotation is available. Atlas Macrophage and native-adult Marco are reported without relabeling.",
    "The native-adult object has no separate iris pigment epithelium population. Anterior and posterior iris pigment epithelium are quantified only from the atlas, kept separate from uveal melanocytes.",
    "Atlas pooled donor labels are mixtures, not independent biological donors. Individual-donor ranges exclude pooled labels.",
    "Only 4590 author-annotated native-adult cells were assigned cell types from 6534 deposited filtered barcodes. SEAM organoid/fetal-model samples were excluded.",
    "Raw-versus-Seurat library-total discrepancies are preserved in geo_adult_iris_audit_summary.json; deposited raw counts were used for normalization.",
    "These transcriptomic summaries do not measure protein, enzyme activity, clinical efficacy, or clinical safety.",
]
INTERPRETATION_LIMITS = [
    "Donor imbalance is large: atlas uveal melanocyte individual donors contribute 2814, 354, 1731, and 4140 cells; adult M-Str donors contribute 2943, 741, and 119 cells. Pooled atlas labels are mixtures and are excluded from individual-donor ranges.",
    "Annotated-population transcript detection is not proof of cell-intrinsic expression: ambient RNA, doublets, pigment ingestion, and annotation error cannot be excluded; sequencing depth and donor composition also differ between tracks.",
    "Clump/melanophage cells are not separately annotated; atlas Macrophage and native-adult Marco are reported only under their author labels and are not relabeled.",
    "Fetal, SEAM organoid, and posterior/other states are not substitutes for adult anterior stroma; atlas Iris_APE and Iris_PPE are kept separate from uveal melanocytes, and the native-adult object has no separate iris pigment epithelium population.",
    "Zero detection is non-detection only, reflecting raw count = 0 with sampling/dropout; it is not evidence of absent biology.",
    "Nuclei versus whole-cell values are labelled by track and are not biological fold changes.",
]
CLAIM_BOUNDARY = (
    "Claim boundary: transcript detection summaries only; no protein, enzyme activity or function, "
    "clinical efficacy, clinical safety, reversibility, pharmacokinetics, dose/regimen, or "
    "clinical-readiness claim; nuclei and whole-cell values are not biological fold changes."
)
CLAIM_FLAGS = {
    "human_iris_transcript_counts_reported": True,
    "single_cell_expression_audit": True,
    "exact_metrics_and_donor_ranges_reported": True,
    "nuclei_vs_whole_cell_not_fold_change": True,
    "protein_measured": False,
    "enzyme_function_measured": False,
    "clinical_efficacy": False,
    "clinical_safety": False,
    "reversibility": False,
    "pharmacokinetics": False,
    "dose_or_regimen": False,
    "clinical_readiness": False,
    "human_or_animal_use_recommendation": False,
}
RAW_FILE_PINS = {
    "artifact_manifest.json": {"bytes": 23158, "sha256": "4b3ff1900f88e2daeceb9c73120bc91f2a07d4ef0e78869fdbef7b05a292a1dd"},
    "artifact_manifest.json.sha256": {"bytes": 126, "sha256": "b6212c76fb429dacf867fa87e5a56f247bffe4f2b43504a2368906f5457a6c26"},
    "metadata/GSE297613_IntegratedDonorIris_Analysis.Rmd.gz": {"bytes": 606, "sha256": "ca3464f6c55cf3ab055b4857a1ff3089b0e9ae0ba162ffc906168447c6a52f22"},
    "metadata/GSE297613_family.soft.gz": {"bytes": 4314, "sha256": "f577acec10dc1205454e89f30807f1ffd2e1fa17ff533a2006630e84b1068f36"},
    "metadata/GSE297613_filelist.txt": {"bytes": 1350, "sha256": "5274e05a591911ed188fddbd86c11f31cdfa98c99b87fd0a061451c99eef746f"},
    "metadata/PMC12660382_fulltext.xml": {"bytes": 140481, "sha256": "01a97fa873b3cbd8d71ad693d23d016926920ae84293f4c451926d3dd625460e"},
    "metadata/article_methods_evidence.json": {"bytes": 9245, "sha256": "669b1a561a62f7858f94f29164a9e5113f64af48b77c980a099b39b7c1e76060"},
    "metadata/cellxgene_collection.json": {"bytes": 20760, "sha256": "3726a63877566b0a726189584e626158904421a7c5872c6b06125300522ed222"},
    "metadata/cellxgene_iris_h5ad_inventory.json": {"bytes": 30741, "sha256": "af9c78f8ce7759dd1cfe738f2a832547b2c025862a332cc0791c4eebeff5a4df"},
    "metadata/cellxgene_iris_labels.json": {"bytes": 6607, "sha256": "d1f3c44ce77696e653e87ef32582d8dd5cc5dde50e165b9ea40bb2643a6adb0e"},
    "metadata/geo_combined_iris_slots.json": {"bytes": 10189, "sha256": "e5da1797e7478a5a6a92b0a2ef02d67ecba31984d6f22e7295a52d0176bc1d7e"},
    "results/REPORT.md": {"bytes": 7986, "sha256": "6e972cda98dfa8aa4e6b4dcd3033e1d00d37f8adebdd7737e5beeb4eccd0d693"},
    "results/bace_population_summary.csv": {"bytes": 7405, "sha256": "0bc7d6417b5f51da0b2c24561bfc63648355d4cff28bdb09ea71ecee9f62d464"},
    "results/cellxgene_donor_population_gene_stats.csv": {"bytes": 217685, "sha256": "3f1772c243bd9e59ae1dadb24b5677a556a33e5dcb6c587c7e697c60c53aff5f"},
    "results/cellxgene_iris_audit_summary.json": {"bytes": 8544, "sha256": "c2987c569c0916a383d9e4079525ebdfdbc83ba921f87f09e1c961cd2764a935"},
    "results/cellxgene_population_gene_stats.csv": {"bytes": 42178, "sha256": "af71fb0616c718ca327ffa8ec1673e26d29daf96db82265771f2d14cfe1ee4bc"},
    "results/combined_key_findings.json": {"bytes": 105875, "sha256": "0d6443f347f125c438c7ffc2495aab64d50486a114c86999924bc50c8dc0871c"},
    "results/geo_adult_iris_audit_summary.json": {"bytes": 9711, "sha256": "fd16a21415cda59f92c79dbbac36773dd21e587f08e74402b312ef2c66b5020d"},
    "results/geo_donor_population_gene_stats.csv": {"bytes": 64862, "sha256": "bfe421b11334cf727f7ba9667ce72fd1d7056cbe0fa5b8a81bbb87bb3bc671e8"},
    "results/geo_population_gene_stats.csv": {"bytes": 22977, "sha256": "21d5bd69236d9ba427167efa3ef68c48acdb5d4dc611f84a33358105a812f68a"},
    "results/validation.json": {"bytes": 1639, "sha256": "d453be0dc260e3503ed996f46a75eb5e9d5967a1020292e4fff3c0e9c9a3a5b0"},
    "scripts/audit_cellxgene_iris.py": {"bytes": 9768, "sha256": "5fc8f29973ed496abb9f5af5157d9020be5d222baa57bb4816f699818aa5adf1"},
    "scripts/audit_geo_adult_iris.py": {"bytes": 15199, "sha256": "2de8e6e2db3d5b41fdbcb8223c3e386aaa0249c488e64032344b569e2f928c53"},
    "scripts/build_manifest.py": {"bytes": 4085, "sha256": "aec9b2f4fa5e766be3758a1448854e253b77d3a0af8e30c555e6f136bf6eae2c"},
    "scripts/build_report.py": {"bytes": 11464, "sha256": "b3753385867fe1410de21aceab10b8cc2dcbdc921d4539d83a688df403ab4b9b"},
    "scripts/extract_article_evidence.py": {"bytes": 1655, "sha256": "822e13ffe95af5ea225de7da7690f0611166667a9adcf19c6af8911642ba80cf"},
    "scripts/inspect_cellxgene.py": {"bytes": 1649, "sha256": "6f8c7375ef533317940dddc9b218982882a26866b13a8d6c04b50ad9533cf8e0"},
    "scripts/inspect_h5ad.py": {"bytes": 1397, "sha256": "c979dce9244d6d0c9718700041807aaaca411f3b1410937ff35777eb7ed2043d"},
    "scripts/inspect_rds.py": {"bytes": 2276, "sha256": "a046176acf5728824c81ef6eac4a55b5057498694afebef503f7a36aec6fae71"},
    "scripts/inspect_rds_slots.py": {"bytes": 2734, "sha256": "5fd2df9a55ceaadce6d63da8edccb68e20cde184fd62768f549ad461f5b52145"},
    "scripts/reproduce.sh": {"bytes": 5741, "sha256": "8caf697396bbca3b1f8529201bc76b5849970a05d16780bbb1d4c30c5c9127d3"},
    "scripts/validate_outputs.py": {"bytes": 5715, "sha256": "06e28c9873f280118246c26b69152574d3ac84c6398bc8effe8481dbc2329475"},
}
RAW_TREE = {"file_count": 32, "tree_sha256": "2657c944ee2a0bdc6c23c085e48e49ffad9c89605d9aad7429aaef1e1e77afd1"}
EXPECTED_EXTERNAL_ONLY_ARTIFACTS = {'downloads/GSE297613_CombinedIris.rds': {'bytes': 697502367,
                                          'sha256': 'eb4fcbe742aa413250e2153e2ab2c6569b892dd6f9cb817c194d59f874d2c404'},
 'downloads/GSE297613_RAW.tar': {'bytes': 327731200,
                                 'sha256': '2bb6eee7da899bfadfbd0dcede80419f58a823a343252ed46a95fe8c6728c490'},
 'downloads/cellxgene_iris_172f5704-8ec1-4f79-bf2c-88fdd19338eb.h5ad': {'bytes': 704151872,
                                                                        'sha256': 'dc50696b177eb47b5bc5160df69a3ab74aba60dc6a402ad6ebca0e5057c5ec4c'},
 'downloads/geo_adult/GSM8995753_IRIS91L_barcodes.tsv.gz': {'bytes': 19865,
                                                            'sha256': '8898b808d999fa9b062c38ea7ab89f8f39f1247257f1dd4fd057a1768b908cdb'},
 'downloads/geo_adult/GSM8995753_IRIS91L_features.tsv.gz': {'bytes': 304728,
                                                            'sha256': '13b4ddb404538b1d1ca4912d283e9d8005ff608c94494eaccd11b8572ab9ab77'},
 'downloads/geo_adult/GSM8995753_IRIS91L_matrix.mtx.gz': {'bytes': 38872231,
                                                          'sha256': 'f7bf73c9b7abaddc2c7358d277002fc440b857b19bb254b8f29e47ec3040db66'},
 'downloads/geo_adult/GSM8995754_IRIS92_barcodes.tsv.gz': {'bytes': 11416,
                                                           'sha256': '686b968edd7b1788ce265ba5411fe62b0607aa8b817d162ec01e513f733c4bb4'},
 'downloads/geo_adult/GSM8995754_IRIS92_features.tsv.gz': {'bytes': 304728,
                                                           'sha256': 'c5518d6f9d00bbca5faec990b548b61248bbc63a7231fd9274caef29ea18115e'},
 'downloads/geo_adult/GSM8995754_IRIS92_matrix.mtx.gz': {'bytes': 14065181,
                                                         'sha256': '22cb7bef0394455dffd38b8bd1820af1c895653b2b461df4c96153e86dc9c12b'},
 'downloads/geo_adult/GSM8995755_IRIS94_barcodes.tsv.gz': {'bytes': 4854,
                                                           'sha256': '4f2eb91d44be2e972217e83a6494807e5d6c868c18cddbd9fbe9fed94d3dbc59'},
 'downloads/geo_adult/GSM8995755_IRIS94_features.tsv.gz': {'bytes': 304728,
                                                           'sha256': '36e377d47a807bf0fa805b7cd535f992c4c85cbd9a91264b1f2c0b91939c190d'},
 'downloads/geo_adult/GSM8995755_IRIS94_matrix.mtx.gz': {'bytes': 3949635,
                                                         'sha256': '01a62d85bdace46c396787d9b0422a818f5dfd2fb5c386255280a4b1da3740f4'},
 'env/package_versions.txt': {'bytes': 554,
                              'sha256': '1d02516d30e5a83ac337756e6ab787fb310858b12173372ef2709ef24165eecd'},
 'logs/cellxgene_collection.headers': {'bytes': 478,
                                       'sha256': '7b617edb5ba7178bbd8b5275020c3285101389e37f4af027dbcd0d1453717b4b'},
 'logs/cellxgene_iris_download.headers': {'bytes': 585,
                                          'sha256': '461411e195e45ddff8bdb741608b10a2b56e076057d0bd329b1d246ab15f47ec'},
 'logs/europepmc_fulltext.headers': {'bytes': 354,
                                     'sha256': 'b0d02850c16d27f766815cecb598231dfdaf6ea238b11d6daaa32d61e9c2d955'},
 'logs/geo_combined_iris_download.headers': {'bytes': 626,
                                             'sha256': 'aba69f5d167f4e8435319302d713068587e6531b2dce5020e4572434734cb11c'},
 'logs/geo_combined_iris_head.body': {'bytes': 626,
                                      'sha256': '6f272ce294dc98261cfcc0dcb25cfb04b7222f0348b02751e3d5e97fb888a86f'},
 'logs/geo_combined_iris_head.headers': {'bytes': 626,
                                         'sha256': '6f272ce294dc98261cfcc0dcb25cfb04b7222f0348b02751e3d5e97fb888a86f'},
 'logs/geo_family_soft.headers': {'bytes': 588,
                                  'sha256': 'b3abb62728f5005569feebf041d78e314f826375d17adc76958013fcb8fb4ddd'},
 'logs/geo_filelist.headers': {'bytes': 618,
                               'sha256': '74d835acfd7ffd1153fbdde9c24a3903d71b795a5fd3b17af1d8f0473507031f'},
 'logs/geo_iris_rmd.headers': {'bytes': 587,
                               'sha256': 'afa950e953021052515ace1d93393c25a4eeb0e85b5b7009e6960c53797a24a1'},
 'logs/geo_raw_download.headers': {'bytes': 592,
                                   'sha256': '2c4619e574bae44cb37fdccd6660922ec4c0cf17dcddd83582014002b1664304'},
 'logs/geo_suppl_listing.headers': {'bytes': 554,
                                    'sha256': '0468aadaef1bb72df8ce4fe62d3869b0cb80212978c60e5493f966ffa01486c8'},
 'logs/iris_h5ad_head.body': {'bytes': 585,
                              'sha256': 'd194846bf3711041f81a81750c226be34eae5a7c6a9729b7b0bfff3bd4289edb'},
 'logs/iris_h5ad_head.headers': {'bytes': 585,
                                 'sha256': 'd194846bf3711041f81a81750c226be34eae5a7c6a9729b7b0bfff3bd4289edb'},
 'logs/nature_article.headers': {'bytes': 720,
                                 'sha256': '920dcef21742c5a80d3bba64199e462b88e1a2bfa53094bf51483660028263b0'},
 'logs/pmc_article.headers': {'bytes': 1659,
                              'sha256': 'adca93e10021c3333afdbf22c456c57cae82486bcb59fb55067d96e23b93bb27'},
 'metadata/geo_combined_iris_rds_tree.json': {'bytes': 5559567,
                                              'sha256': '874a7c09b6cff9373afe05951ca0f2a199d5a562659711a7374df0381e54807b'},
 'metadata/geo_suppl_listing.html': {'bytes': 1717,
                                     'sha256': '4e6b92fa44991344b84b612e27631fd219bf0763c06754c869a15c13f82f8775'},
 'metadata/nature_article.html': {'bytes': 150,
                                  'sha256': 'dc9b4d151c92806167d1b4f230201c05e72a44690ce4c52e25ee7af9c1c31dac'},
 'metadata/pmc_article.html': {'bytes': 21353,
                               'sha256': '3b2dfced6edf1d893d4687ac2d4b54e812c975040eb6028231e619226ed35f05'},
 'results/geo_adult_cell_annotations.csv': {'bytes': 461186,
                                            'sha256': 'ee2a3486eead704b8f9990e795f361ffb21aed1c2c6f5a5691389c10b7a08e95'},
 'scripts/__pycache__/inspect_rds_slots.cpython-312.pyc': {'bytes': 5016,
                                                           'sha256': 'b7b6fd7be772b7bb9ee3515f1bb78076893c6692c8ad0ebe2b2ec71ba23abbe4'}}
EXPECTED_CORE_RESULT_FILES = [
    "results/REPORT.md", "results/bace_population_summary.csv",
    "results/cellxgene_donor_population_gene_stats.csv",
    "results/cellxgene_iris_audit_summary.json",
    "results/cellxgene_population_gene_stats.csv",
    "results/combined_key_findings.json", "results/geo_adult_cell_annotations.csv",
    "results/geo_adult_iris_audit_summary.json",
    "results/geo_donor_population_gene_stats.csv", "results/geo_population_gene_stats.csv",
]
EXPECTED_MANIFEST_NETWORK_POLICY = "Bounded curl connect/overall timeouts and maximum response sizes; no redirect following; no credentials read, supplied, or persisted"
EXPECTED_MANIFEST_REPOSITORY_MODIFICATIONS = "none; all work remained under /tmp/bace-iris-expression-2026-12-17"
EXPECTED_DONOR_ZERO_DETECTION_COUNTS = {"cellxgene": 42, "geo": 35}
EXPECTED_EXPANDED_DONOR_RUN_PATH = "analysis/bace-expanded-donor-run-2026-12-16"
EXPECTED_EXPANDED_DONOR_RECEIPT_SHA256 = "5f747f44c789636ffbd2c8b930d38d6f1bdc9918ff0844413e4a67d052eabfd5"
EXPECTED_EXPANDED_DONOR_TREE = {"file_count": 13, "tree_sha256": "724ab8a5e669151f9722aa2261754f56e1a5bdc27d458e344d8519c17ae77ba3"}
PRESERVATION_RECORD = {
    "expanded_donor_run": EXPECTED_EXPANDED_DONOR_RUN_PATH,
    "expanded_donor_receipt_sha256": EXPECTED_EXPANDED_DONOR_RECEIPT_SHA256,
    "expanded_donor_tree": EXPECTED_EXPANDED_DONOR_TREE,
    "unchanged": True,
}
SOURCE_SCRIPTS = {
    "analysis/run_bace_human_iris_expression.py",
    "analysis/verify_bace_human_iris_expression.py",
    "analysis/test_bace_human_iris_expression.py",
}
RUN_FILES = {"HUMAN_IRIS_EXPRESSION_AUDIT.md", "source_provenance.json"}
RECEIPT_KEYS = {
    "schema", "packet", "date", "base_commit", "branch", "status", "external_root",
    "dataset_identifiers", "source_urls", "download_hashes", "raw_tree", "raw_artifacts",
    "denominators", "population_counts", "donor_label_cell_counts", "gene_panel",
    "feature_mapping", "exact_metrics", "donor_ranges", "zero_detection_rows",
    "limitations", "interpretation_limits", "claim_boundary", "claim_flags",
    "validation_status", "unified_wave_accounting", "wave15_preservation",
    "analysis_sources", "expected_file_inventory", "outputs",
}
NUMERIC_FIELDS = ("detection_fraction", "mean_raw_counts", "mean_cp10k",
                  "mean_log1p_cp10k", "mean_log1p_cp10k_detected",
                  "median_log1p_cp10k_detected")
INT_FIELDS = ("n_cells", "n_detected")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def meta(path: Path) -> dict[str, Any]:
    return {"bytes": path.stat().st_size, "sha256": sha(path)}


def valid_hash(value: Any) -> bool:
    return isinstance(value, str) and HEX64.fullmatch(value) is not None


def pairs_no_duplicates(pairs):
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate JSON key: {key}")
        out[key] = value
    return out


def no_constant(token):
    raise ValueError(f"non-finite JSON constant: {token}")


def load_strict(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"),
                      object_pairs_hook=pairs_no_duplicates, parse_constant=no_constant)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def numeric_row(row: dict[str, str]) -> dict[str, Any]:
    out: dict[str, Any] = dict(row)
    for key in INT_FIELDS:
        out[key] = int(row[key])
    for key in NUMERIC_FIELDS:
        out[key] = float(row[key]) if row[key] != "" else None
    return out


def close(a: float, b: float, tol: float = 1e-12) -> bool:
    return math.isclose(float(a), float(b), rel_tol=0.0, abs_tol=tol)


def tree_record(root: Path) -> dict[str, Any]:
    files = sorted(path for path in root.rglob("*") if path.is_file())
    tree = "".join(f"{path.relative_to(root).as_posix()}\0{sha(path)}\n" for path in files)
    return {"file_count": len(files), "tree_sha256": sha_bytes(tree.encode())}


def validate_manifest_pins(manifest: dict[str, Any], present_files: set[str]) -> None:
    require(manifest.get("schema_version") == "1.0", "external manifest schema drift")
    require(manifest.get("root") == EXTERNAL_ROOT, "external manifest root drift")
    require(manifest.get("network_policy") == EXPECTED_MANIFEST_NETWORK_POLICY,
            "external manifest network policy drift")
    require(manifest.get("repository_modifications") == EXPECTED_MANIFEST_REPOSITORY_MODIFICATIONS,
            "external manifest repository modification field drift")
    artifacts = manifest.get("artifacts")
    require(isinstance(artifacts, list) and artifacts, "external manifest artifacts missing")
    seen_rel: set[str] = set()
    seen_path: set[str] = set()
    by_rel: dict[str, dict[str, Any]] = {}
    for item in artifacts:
        require(isinstance(item, dict) and set(item) == {"path", "relative_path", "bytes", "sha256"},
                "external manifest artifact schema drift")
        rel, path, nbytes, digest = item["relative_path"], item["path"], item["bytes"], item["sha256"]
        require(isinstance(rel, str) and rel and not rel.startswith("/") and ".." not in Path(rel).parts,
                f"external manifest relative path shape drift: {rel!r}")
        require(isinstance(path, str) and path == f"{EXTERNAL_ROOT}/{rel}",
                f"external manifest artifact path drift: {rel}")
        require(type(nbytes) is int and nbytes > 0, f"external manifest artifact byte shape drift: {rel}")
        require(valid_hash(digest), f"external manifest artifact hash shape drift: {rel}")
        require(rel not in seen_rel, f"duplicate external manifest relative_path: {rel}")
        require(path not in seen_path, f"duplicate external manifest path: {path}")
        seen_rel.add(rel)
        seen_path.add(path)
        by_rel[rel] = item
    copied = present_files - {"artifact_manifest.json", "artifact_manifest.json.sha256"}
    require(set(by_rel) == copied | set(EXPECTED_EXTERNAL_ONLY_ARTIFACTS),
            "external manifest artifact inventory drift")
    for rel, pin in EXPECTED_EXTERNAL_ONLY_ARTIFACTS.items():
        got = by_rel[rel]
        require(got["bytes"] == pin["bytes"] and got["sha256"] == pin["sha256"],
                f"external-only manifest artifact pin drift: {rel}")
    core = manifest.get("core_result_hashes")
    require(isinstance(core, dict) and sorted(core) == sorted(EXPECTED_CORE_RESULT_FILES),
            "external manifest core_result_hashes key set drift")
    for rel, entry in core.items():
        require(isinstance(entry, dict) and set(entry) == {"path", "relative_path", "bytes", "sha256"},
                f"core_result_hashes schema drift: {rel}")
        require(entry["relative_path"] == rel and entry["path"] == f"{EXTERNAL_ROOT}/{rel}",
                f"core_result_hashes path drift: {rel}")
        require(type(entry["bytes"]) is int and entry["bytes"] > 0 and valid_hash(entry["sha256"]),
                f"core_result_hashes shape drift: {rel}")
        require(rel in by_rel and entry == by_rel[rel],
                f"core_result_hashes versus manifest artifact drift: {rel}")


def validate_core_result_hashes(manifest: dict[str, Any], raw_dir: Path,
                                raw_artifacts: dict[str, dict[str, Any]]) -> None:
    for rel, entry in manifest["core_result_hashes"].items():
        if rel in raw_artifacts:
            require(entry["bytes"] == raw_artifacts[rel]["bytes"]
                    and entry["sha256"] == raw_artifacts[rel]["sha256"],
                    f"core_result_hashes versus current file drift: {rel}")
        current = raw_dir / rel
        if current.is_file():
            require(meta(current)["bytes"] == entry["bytes"] and meta(current)["sha256"] == entry["sha256"],
                    f"core_result_hashes versus present file drift: {rel}")


def validate_raw_report_tables(text: str, bace: list[dict[str, Any]],
                               cx_pop: list[dict[str, Any]], geo_pop: list[dict[str, Any]],
                               donor_ranges: dict[str, Any]) -> None:
    lines = text.splitlines()
    labels = {"Normal atlas nuclei": "cellxgene", "Native adult cells": "geo"}

    def rows_after(header: str) -> list[list[str]]:
        matches = [i for i, line in enumerate(lines) if line.strip() == header]
        require(len(matches) == 1, f"raw report table header drift: {header}")
        idx = matches[0] + 1
        if idx < len(lines) and lines[idx].startswith("|---"):
            idx += 1
        rows = []
        while idx < len(lines) and lines[idx].startswith("|"):
            rows.append([cell.strip() for cell in lines[idx].strip().strip("|").split("|")])
            idx += 1
        return rows

    def detection_cell(row: dict[str, Any]) -> str:
        return f"{row['n_detected']}/{row['n_cells']} ({100 * row['detection_fraction']:.2f}%)"

    bace_rows = rows_after("| Track | Population | n | BACE2 detection | BACE2 mean | BACE1 detection | BACE1 mean |")
    require(len(bace_rows) == 14, "raw report BACE table row count drift")
    grouped: dict[tuple[str, str], dict[str, dict[str, Any]]] = {}
    for row in bace:
        grouped.setdefault((row["track"], row["population"]), {})[row["gene"]] = row
    seen = set()
    for cells in bace_rows:
        require(len(cells) == 7, "raw report BACE table column drift")
        track = labels.get(cells[0])
        key = (track, cells[1])
        require(track is not None and key in grouped and key not in seen,
                f"raw report BACE table identity drift: {cells[0]} {cells[1]}")
        seen.add(key)
        pair = grouped[key]
        n_cells = int(cells[2])
        require(n_cells == pair["BACE2"]["n_cells"] == pair["BACE1"]["n_cells"],
                f"raw report BACE cell-count drift: {key}")
        require(cells[3] == detection_cell(pair["BACE2"]), f"raw report BACE2 detection drift: {key}")
        require(cells[4] == f"{pair['BACE2']['mean_log1p_cp10k']:.3f}", f"raw report BACE2 mean drift: {key}")
        require(cells[5] == detection_cell(pair["BACE1"]), f"raw report BACE1 detection drift: {key}")
        require(cells[6] == f"{pair['BACE1']['mean_log1p_cp10k']:.3f}", f"raw report BACE1 mean drift: {key}")
    require(seen == set(grouped), "raw report BACE population set drift")

    panel_rows = rows_after("| Track | Population | Gene | Detection | Mean CP10K | Mean log1p(CP10K) |")
    require(len(panel_rows) == 24, "raw report panel table row count drift")
    pop_rows = {
        ("cellxgene", "Uveal_Melanocyte"): {r["gene"]: r for r in cx_pop if r["population"] == "Uveal_Melanocyte"},
        ("geo", "M-Str"): {r["gene"]: r for r in geo_pop if r["population"] == "M-Str"},
    }
    seen = set()
    for cells in panel_rows:
        require(len(cells) == 6, "raw report panel table column drift")
        track = labels.get(cells[0])
        key = (track, cells[1], cells[2])
        require(track is not None and (track, cells[1]) in pop_rows and cells[2] in pop_rows[(track, cells[1])],
                f"raw report panel identity drift: {cells[:3]}")
        require((track, cells[1], cells[2]) not in seen, f"raw report panel duplicate row: {key}")
        seen.add(key)
        row = pop_rows[(track, cells[1])][cells[2]]
        require(cells[3] == detection_cell(row), f"raw report panel detection drift: {key}")
        require(cells[4] == f"{row['mean_cp10k']:.3f}", f"raw report panel mean CP10K drift: {key}")
        require(cells[5] == f"{row['mean_log1p_cp10k']:.3f}", f"raw report panel mean log1p drift: {key}")
    require(len(seen) == 24, "raw report panel set drift")

    donor_rows = rows_after("| Track | Gene | Donor cell counts | Detection range | Mean log1p(CP10K) range |")
    require(len(donor_rows) == 4, "raw report donor table row count drift")
    seen = set()
    for cells in donor_rows:
        require(len(cells) == 5, "raw report donor table column drift")
        label, gene = cells[0], cells[1]
        require(label in donor_ranges and gene in donor_ranges[label],
                f"raw report donor identity drift: {label} {gene}")
        require((label, gene) not in seen, f"raw report donor duplicate row: {label} {gene}")
        seen.add((label, gene))
        values = donor_ranges[label][gene]
        counts = "; ".join(f"{donor}={count}" for donor, count in sorted(values["donor_cell_counts"].items()))
        require(cells[2] == counts, f"raw report donor cell counts drift: {label} {gene}")
        require(cells[3] == f"{100 * values['detection_fraction_min']:.2f}%–{100 * values['detection_fraction_max']:.2f}%",
                f"raw report donor detection range drift: {label} {gene}")
        require(cells[4] == f"{values['mean_log1p_cp10k_min']:.3f}–{values['mean_log1p_cp10k_max']:.3f}",
                f"raw report donor mean range drift: {label} {gene}")


def assert_no_unsupported_claims(text: str, label: str) -> None:
    normalized = re.sub(r"\s+", " ", text.lower())
    clauses = re.split(r"[.!?;\n]+|\b(?:but|however|nevertheless|nonetheless|yet)\b", normalized)
    micro = [piece for clause in clauses for piece in clause.split(",")]
    item = r"(?:protein|enzyme\s+activity|enzyme\s+function|clinical\s+efficacy|clinical\s+safety|efficacy|safety|reversibility|pharmacokinetics|pk|dose|regimen|clinical\s+readiness)"
    combined = item + r"(?:\s*,\s*" + item + r")*(?:\s*,?\s*(?:and|or)\s*" + item + r")?\s+(?:is|are|was|were|has\s+been|have\s+been)?\s*(?:established|validated|achieved|confirmed|demonstrated|measured|proven|proved|shown|supported)\b"
    patterns = [
        r"\b(?:clinical\s+efficacy|clinical\s+safety|efficacy|safety)\s+(?:is|was|has\s+been)?\s*(?:established|validated|achieved|confirmed|demonstrated|proven|proved|shown|supported)\b",
        r"\b(?:protein|enzyme\s+activity|enzyme\s+function)\s+(?:is|was|has\s+been)?\s*(?:measured|demonstrated|confirmed|established|shown)\b",
        combined,
        r"\b(?:safe|harmless)\s+(?:for|in)\s+(?:humans?|animals?)\b",
        r"\brecommended\s+(?:dose|doses|dosing|regimen|regimens)\b",
        r"\bclinically\s+ready\b",
        r"\bi\s+recommend\b",
    ]
    def check(clause: str, pattern: str) -> None:
        for match in re.finditer(pattern, clause):
            if re.search(r"(?:^|\s)(?:no|not|never|without)$", clause[:match.start()].strip()):
                continue
            raise ValueError(f"unsupported affirmative claim in {label}: {match.group(0)}")
    for clause in clauses:
        check(clause, combined)
    for clause in micro:
        for pattern in patterns:
            check(clause, pattern)


def validate_table_rows(rows: list[dict[str, str]], label: str) -> dict[tuple[str, str], list[dict[str, Any]]]:
    require(rows, f"{label}: empty table")
    groups: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in rows:
        require(row["gene"] in FEATURE_MAPPING, f"{label}: unknown gene {row['gene']}")
        require(row["ensembl_ids"] == FEATURE_MAPPING[row["gene"]],
                f"{label}: Ensembl ID drift for {row['gene']}")
        n_cells = int(row["n_cells"])
        n_detected = int(row["n_detected"])
        require(n_cells > 0 and 0 <= n_detected <= n_cells, f"{label}: invalid cell counts")
        require(close(float(row["detection_fraction"]), n_detected / n_cells, 1e-15),
                f"{label}: detection fraction mismatch")
        for key in ("mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k"):
            value = float(row[key])
            require(math.isfinite(value) and value >= 0, f"{label}: invalid {key}")
        if n_detected:
            require(float(row["mean_log1p_cp10k_detected"]) > 0, f"{label}: detected mean not positive")
            require(float(row["median_log1p_cp10k_detected"]) > 0, f"{label}: detected median not positive")
        else:
            require(row["mean_log1p_cp10k_detected"] == "" and row["median_log1p_cp10k_detected"] == "",
                    f"{label}: zero-detection detected-only field not empty")
        groups.setdefault((row["population"], row["donor_label"]), []).append(numeric_row(row))
    for key, group in groups.items():
        require(len(group) == 12 and {row["gene"] for row in group} == set(GENES),
                f"{label}: incomplete 12-gene group {key}")
    return groups


def heterogeneity_from_donor_rows(rows: list[dict[str, Any]], population: str) -> dict[str, Any]:
    result = {}
    for gene in GENES:
        selected = [row for row in rows if row["population"] == population
                    and row["donor_resolution"] == "individual" and row["gene"] == gene]
        require(selected, f"{population} {gene}: no individual donor rows")
        fractions = [row["detection_fraction"] for row in selected]
        means = [row["mean_log1p_cp10k"] for row in selected]
        result[gene] = {
            "n_individual_donors": len(selected),
            "donor_cell_counts": {row["donor_label"]: row["n_cells"] for row in selected},
            "donors_with_any_detection": sum(row["n_detected"] > 0 for row in selected),
            "detection_fraction_min": min(fractions),
            "detection_fraction_max": max(fractions),
            "detection_fraction_range": max(fractions) - min(fractions),
            "mean_log1p_cp10k_min": min(means),
            "mean_log1p_cp10k_max": max(means),
        }
    return result


def metric_subset(rows: list[dict[str, Any]], track: str, population: str) -> dict[str, Any]:
    selected = [row for row in rows if row["population"] == population]
    require(len(selected) == 12, f"{track} {population}: expected 12 genes")
    n_cells = selected[0]["n_cells"]
    require(all(row["n_cells"] == n_cells for row in selected), f"{track} {population}: n_cells drift")
    by_gene = {row["gene"]: row for row in selected}
    result: dict[str, Any] = {"n_cells": n_cells}
    for gene in GENES:
        row = by_gene[gene]
        result[gene] = {
            "n_detected": row["n_detected"],
            "detection_fraction": row["detection_fraction"],
            "mean_cp10k": row["mean_cp10k"],
            "mean_log1p_cp10k": row["mean_log1p_cp10k"],
        }
    return result


def assert_metrics(actual: dict[str, Any], expected: dict[str, Any]) -> None:
    require(set(actual) == set(expected), "core metric gene set drift")
    require(actual["n_cells"] == expected["n_cells"], "core n_cells drift")
    for gene in GENES:
        require(gene in actual and gene in expected, f"core metric missing gene: {gene}")
        for key in ("n_detected", "detection_fraction", "mean_cp10k", "mean_log1p_cp10k"):
            value, wanted = actual[gene][key], expected[gene][key]
            if isinstance(wanted, int):
                require(value == wanted, f"core metric drift: {gene} {key}")
            else:
                require(close(value, wanted), f"core metric drift: {gene} {key}")


def assert_range_dict(actual: dict[str, Any], expected: dict[str, Any]) -> None:
    require(set(actual) == set(expected), "donor range gene set drift")
    for gene, wanted in expected.items():
        got = actual[gene]
        require(set(got) == set(wanted), f"donor range keys drift: {gene}")
        require(got["donor_cell_counts"] == wanted["donor_cell_counts"], f"donor cell counts drift: {gene}")
        for key in ("n_individual_donors", "donors_with_any_detection"):
            require(got[key] == wanted[key], f"donor count drift: {gene} {key}")
        for key in ("detection_fraction_min", "detection_fraction_max", "detection_fraction_range",
                    "mean_log1p_cp10k_min", "mean_log1p_cp10k_max"):
            require(close(got[key], wanted[key]), f"donor range drift: {gene} {key}")


def derive_raw(raw_dir: Path) -> dict[str, Any]:
    raw_dir = raw_dir.resolve()
    actual_files = {path.relative_to(raw_dir).as_posix() for path in raw_dir.rglob("*") if path.is_file()}
    require(actual_files == set(RAW_FILE_PINS), "raw artifact inventory drift")
    raw_artifacts = {}
    for relative in sorted(actual_files):
        m = meta(raw_dir / relative)
        require(m == RAW_FILE_PINS[relative], f"raw artifact byte/hash drift: {relative}")
        raw_artifacts[relative] = m
    require(tree_record(raw_dir) == RAW_TREE, "raw tree hash drift")
    manifest = load_strict(raw_dir / "artifact_manifest.json")
    validate_manifest_pins(manifest, actual_files)
    require(manifest["schema_version"] == "1.0", "external manifest schema drift")
    require(manifest["dataset_identifiers"] == DATASET_IDENTIFIERS, "dataset identifier drift")
    require(manifest["source_urls"] == SOURCE_URLS, "source URL drift")
    expected_download_hashes = {
        label: {"path": f"{EXTERNAL_ROOT}/{item['relative_path']}", "relative_path": item["relative_path"],
                "bytes": item["bytes"], "sha256": item["sha256"], "source_url": item["source_url"]}
        for label, item in DOWNLOAD_PINS.items()
    }
    require(manifest["download_hashes"] == expected_download_hashes, "download hash pins drift")
    manifest_sha = sha(raw_dir / "artifact_manifest.json")
    manifest_sha_text = (raw_dir / "artifact_manifest.json.sha256").read_text(encoding="utf-8").strip()
    require(manifest_sha_text == f"{manifest_sha}  {EXTERNAL_ROOT}/artifact_manifest.json",
            "external manifest SHA-256 file drift")
    artifacts_by_rel = {item["relative_path"]: item for item in manifest["artifacts"]}
    for relative, m in raw_artifacts.items():
        if relative in {"artifact_manifest.json", "artifact_manifest.json.sha256"}:
            continue
        require(relative in artifacts_by_rel, f"raw artifact absent from external manifest: {relative}")
        require(artifacts_by_rel[relative]["bytes"] == m["bytes"]
                and artifacts_by_rel[relative]["sha256"] == m["sha256"],
                f"raw artifact versus manifest drift: {relative}")
    validate_core_result_hashes(manifest, raw_dir, raw_artifacts)
    results = raw_dir / "results"
    cx_pop_raw = read_csv(results / "cellxgene_population_gene_stats.csv")
    cx_donor_raw = read_csv(results / "cellxgene_donor_population_gene_stats.csv")
    geo_pop_raw = read_csv(results / "geo_population_gene_stats.csv")
    geo_donor_raw = read_csv(results / "geo_donor_population_gene_stats.csv")
    bace_raw = read_csv(results / "bace_population_summary.csv")
    require((len(cx_pop_raw), len(cx_donor_raw), len(geo_pop_raw), len(geo_donor_raw), len(bace_raw))
            == (108, 636, 60, 180, 28), "table row-count drift")
    cx_pop_groups = validate_table_rows(cx_pop_raw, "cellxgene population")
    cx_donor_groups = validate_table_rows(cx_donor_raw, "cellxgene donor")
    geo_pop_groups = validate_table_rows(geo_pop_raw, "geo population")
    geo_donor_groups = validate_table_rows(geo_donor_raw, "geo donor")
    require((len(cx_pop_groups), len(cx_donor_groups), len(geo_pop_groups), len(geo_donor_groups))
            == (9, 53, 5, 15), "table group-count drift")
    cx_pop = [numeric_row(row) for row in cx_pop_raw]
    cx_donor = [numeric_row(row) for row in cx_donor_raw]
    geo_pop = [numeric_row(row) for row in geo_pop_raw]
    geo_donor = [numeric_row(row) for row in geo_donor_raw]
    bace = [numeric_row(row) for row in bace_raw]
    cx_summary = load_strict(results / "cellxgene_iris_audit_summary.json")
    geo_summary = load_strict(results / "geo_adult_iris_audit_summary.json")
    combined = load_strict(results / "combined_key_findings.json")
    validation = load_strict(results / "validation.json")
    require(cx_summary["dataset_id"] == DATASET_IDENTIFIERS["cellxgene_iris_dataset"]
            and cx_summary["dataset_version_id"] == DATASET_IDENTIFIERS["cellxgene_iris_dataset_version"]
            and cx_summary["collection_id"] == DATASET_IDENTIFIERS["cellxgene_collection"],
            "CELLxGENE dataset identity drift")
    require(cx_summary["n_cells"] == 57422 and cx_summary["n_individual_donors"] == 4,
            "CELLxGENE denominator drift")
    require(cx_summary["suspension_type"] == "nucleus" and cx_summary["assay"] == "10x 3' v3",
            "CELLxGENE assay drift")
    require(cx_summary["population_cell_counts"] == POPULATION_COUNTS_CELLXGENE,
            "CELLxGENE population counts drift")
    require(cx_summary["donor_label_cell_counts"] == DONOR_LABEL_CELL_COUNTS_CELLXGENE,
            "CELLxGENE donor counts drift")
    require(set(cx_summary["individual_donor_labels"]) == {
        "sanes2022_Hu0216", "sanes2022_Hu0218", "sanes2022_Hu0220", "sanes2022_Hu0235"},
        "CELLxGENE individual donor labels drift")
    require(set(cx_summary["pooled_donor_labels"]) == {
        "pooled [sanes2022_Hu0216,sanes2022_Hu0218]",
        "pooled [sanes2022_Hu0220,sanes2022_Hu0235]"}, "CELLxGENE pooled donor labels drift")
    require(cx_summary["feature_mapping"] == FEATURE_MAPPING
            and geo_summary["feature_mapping"] == FEATURE_MAPPING
            and cx_summary["feature_mapping"] == geo_summary["feature_mapping"],
            "feature mapping drift")
    geo_required = {
        "dataset_id": "GSE297613", "bioproject": "PRJNA1265260",
        "doi": "10.1038/s41467-025-65653-8", "n_annotated_cells": 4590,
        "n_raw_filtered_barcodes": 6534, "n_individual_donors": 3,
        "assay": "10x Chromium Single Cell 3' v3", "population_cell_counts": POPULATION_COUNTS_GEO,
    }
    for key, expected in geo_required.items():
        require(geo_summary[key] == expected, f"GEO summary drift: {key}")
    require("SEAM organoid samples excluded" in geo_summary["state"], "GEO SEAM exclusion drift")
    require("6534" in geo_summary["denominator_note"] and "4590" in geo_summary["denominator_note"],
            "GEO denominator note drift")
    require(cx_summary["clump_melanophage_limitation"] ==
            "No separate clump or melanophage annotation is present; only Macrophage is quantified.",
            "clump/melanophage limitation drift")
    require("No separate iris pigment epithelium or clump/melanophage population"
            in geo_summary["annotation_limitations"], "adult annotation limitation drift")
    donor_validation = geo_summary["donor_validation"]
    require(set(donor_validation) == {"I91", "I92", "I94"}, "GEO donor keys drift")
    require(sum(item["raw_filtered_barcodes"] for item in donor_validation.values()) == 6534,
            "GEO raw filtered barcode sum drift")
    require(sum(item["annotated_cells"] for item in donor_validation.values()) == 4590,
            "GEO annotated cell sum drift")
    require(donor_validation["I91"]["raw_filtered_barcodes"] == 3667
            and donor_validation["I92"]["raw_filtered_barcodes"] == 2043
            and donor_validation["I94"]["raw_filtered_barcodes"] == 824,
            "GEO per-donor barcode counts drift")
    require(donor_validation["I91"]["annotated_cells"] == 3402
            and donor_validation["I92"]["annotated_cells"] == 948
            and donor_validation["I94"]["annotated_cells"] == 240,
            "GEO per-donor annotated counts drift")
    cx_donor_totals = {}
    for group in cx_donor_groups.values():
        n_cells = group[0]["n_cells"]
        require(all(row["n_cells"] == n_cells for row in group), "CELLxGENE donor group n_cells drift")
        donor_label = group[0]["donor_label"]
        cx_donor_totals[donor_label] = cx_donor_totals.get(donor_label, 0) + n_cells
    require(cx_donor_totals == DONOR_LABEL_CELL_COUNTS_CELLXGENE, "CELLxGENE donor table totals drift")
    for population, expected in POPULATION_COUNTS_CELLXGENE.items():
        require(cx_pop_groups[(population, "ALL")][0]["n_cells"] == expected,
                f"CELLxGENE population table count drift: {population}")
        donor_sum = sum(groups[0]["n_cells"] for (pop, _), groups in cx_donor_groups.items()
                        if pop == population)
        require(donor_sum == expected, f"CELLxGENE donor sum drift: {population}")
        require({row["donor_label"] for row in cx_donor if row["population"] == population}
                <= set(DONOR_LABEL_CELL_COUNTS_CELLXGENE), f"CELLxGENE unexpected donor label: {population}")
    for population, expected in POPULATION_COUNTS_GEO.items():
        require(geo_pop_groups[(population, "ALL")][0]["n_cells"] == expected,
                f"GEO population table count drift: {population}")
        donor_sum = sum(groups[0]["n_cells"] for (pop, _), groups in geo_donor_groups.items()
                        if pop == population)
        require(donor_sum == expected, f"GEO donor sum drift: {population}")
        require(len({row["donor_label"] for row in geo_donor if row["population"] == population}) == 3,
                f"GEO donor labels incomplete: {population}")
    cx_het = heterogeneity_from_donor_rows(cx_donor, "Uveal_Melanocyte")
    geo_het = heterogeneity_from_donor_rows(geo_donor, "M-Str")
    require(cx_summary["uveal_melanocyte_donor_heterogeneity"] == cx_het,
            "CELLxGENE heterogeneity drift")
    require(geo_summary["m_str_donor_heterogeneity"] == geo_het, "GEO heterogeneity drift")
    assert_range_dict(cx_het, EXPECTED_DONOR_HETEROGENEITY["normal_atlas_uveal_melanocyte"])
    assert_range_dict(geo_het, EXPECTED_DONOR_HETEROGENEITY["native_adult_m_str"])
    donor_zero_counts = {
        "cellxgene": sum(row["n_detected"] == 0 for row in cx_donor),
        "geo": sum(row["n_detected"] == 0 for row in geo_donor),
    }
    require(donor_zero_counts == EXPECTED_DONOR_ZERO_DETECTION_COUNTS,
            "donor-level zero-detection counts drift")
    donor_ranges = {
        "normal_atlas_uveal_melanocyte": {gene: cx_het[gene] for gene in ("BACE1", "BACE2")},
        "native_adult_m_str": {gene: geo_het[gene] for gene in ("BACE1", "BACE2")},
    }
    assert_range_dict(donor_ranges["normal_atlas_uveal_melanocyte"],
                      EXPECTED_DONOR_RANGES["normal_atlas_uveal_melanocyte"])
    assert_range_dict(donor_ranges["native_adult_m_str"],
                      EXPECTED_DONOR_RANGES["native_adult_m_str"])
    require(combined["stromal_melanocyte_bace_donor_ranges"] == donor_ranges,
            "combined donor ranges drift")
    exact_metrics = {
        "normal_atlas_uveal_melanocyte": metric_subset(cx_pop, "cellxgene", "Uveal_Melanocyte"),
        "native_adult_m_str": metric_subset(geo_pop, "geo", "M-Str"),
    }
    assert_metrics(exact_metrics["normal_atlas_uveal_melanocyte"],
                   EXPECTED_METRICS["normal_atlas_uveal_melanocyte"])
    assert_metrics(exact_metrics["native_adult_m_str"],
                   EXPECTED_METRICS["native_adult_m_str"])
    expected_bace = []
    for track, rows in (("cellxgene", cx_pop), ("geo", geo_pop)):
        for row in rows:
            if row["gene"] in ("BACE2", "BACE1"):
                expected_bace.append({**row, "track": track})
    require(len(combined["bace_population_findings"]) == 28, "combined BACE findings count drift")
    require({(r["track"], r["population"], r["gene"]): r
             for r in combined["bace_population_findings"]}
            == {(r["track"], r["population"], r["gene"]): r for r in expected_bace},
            "combined BACE findings drift")
    summary_keys = ("track", "source", "dataset_id", "population", "population_description",
                    "n_cells", "gene", "ensembl_ids", "n_detected", "detection_fraction",
                    "mean_raw_counts", "mean_cp10k", "mean_log1p_cp10k",
                    "mean_log1p_cp10k_detected", "median_log1p_cp10k_detected")
    bace_typed = [{**numeric_row(row), "track": row["track"]} for row in bace_raw]
    require(len(bace) == 28, "BACE summary parse drift")
    require({(r["track"], r["population"], r["gene"]): {k: r[k] for k in summary_keys}
             for r in bace_typed}
            == {(r["track"], r["population"], r["gene"]): {k: r[k] for k in summary_keys}
                for r in expected_bace}, "BACE summary row drift")
    expected_panel = {
        "cellxgene": {
            population: [row for row in cx_pop if row["population"] == population]
            for population in ("Uveal_Melanocyte", "Iris_APE", "Iris_PPE")
        },
        "geo": {"M-Str": [row for row in geo_pop if row["population"] == "M-Str"]},
    }
    require(combined["pigment_compartment_full_gene_panel"] == expected_panel,
            "pigment panel drift")
    for track, population_rows in expected_panel.items():
        for population, rows in population_rows.items():
            require(len(rows) == 12 and {row["gene"] for row in rows} == set(GENES),
                    f"incomplete pigment panel: {track} {population}")
    expected_zero = [{**row, "track": track}
                     for track, rows in (("cellxgene", cx_pop), ("geo", geo_pop))
                     for row in rows if row["n_detected"] == 0]
    require({(r["track"], r["population"], r["gene"]): r
             for r in combined["zero_detection_population_gene_rows"]}
            == {(r["track"], r["population"], r["gene"]): r for r in expected_zero},
            "zero-detection rows drift")
    require({(r["track"], r["population"], r["gene"]): (r["n_detected"], r["n_cells"])
             for r in expected_zero}
            == {("geo", "Marco", "OCA2"): (0, 81), ("geo", "Vessel", "TYR"): (0, 45),
                ("geo", "Vessel", "SLC24A5"): (0, 45), ("geo", "Vessel", "SLC45A2"): (0, 45),
                ("geo", "Vessel", "OCA2"): (0, 45)}, "zero-detection row identity drift")
    require(combined["genes"] == GENES, "gene panel list drift")
    require(combined["sources"]["cellxgene"] == cx_summary
            and combined["sources"]["geo"] == geo_summary, "combined sources drift")
    require(combined["limitations"] == EXPECTED_LIMITATIONS, "limitations drift")
    require(combined["primary_outputs"] == [
        "cellxgene_population_gene_stats.csv", "cellxgene_donor_population_gene_stats.csv",
        "geo_population_gene_stats.csv", "geo_donor_population_gene_stats.csv",
        "geo_adult_cell_annotations.csv", "bace_population_summary.csv"],
        "primary outputs drift")
    require(validation["status"] == "PASS"
            and validation["feature_mapping_identical_across_tracks"] is True,
            "validation status drift")
    require(validation["geo_annotations"]["rows"] == 4590
            and validation["geo_annotations"]["unique_barcodes"] == 4590
            and validation["geo_annotations"]["population_counts"] == POPULATION_COUNTS_GEO
            and validation["geo_annotations"]["valid"] is True,
            "validation annotation accounting drift")
    expected_validation = {
        "download_integrity": {
            item["relative_path"]: {"bytes": item["bytes"], "sha256": item["sha256"], "valid": True}
            for item in DOWNLOAD_PINS.values()
        },
        "feature_mapping_identical_across_tracks": True,
        "geo_annotations": {
            "population_counts": POPULATION_COUNTS_GEO, "rows": 4590,
            "unique_barcodes": 4590, "valid": True,
        },
        "status": "PASS",
        "tables": {
            "cellxgene": {
                "complete_12_gene_groups": 62, "donor_rows": 636,
                "population_cell_counts": POPULATION_COUNTS_CELLXGENE,
                "population_rows": 108, "valid": True,
            },
            "geo": {
                "complete_12_gene_groups": 20, "donor_rows": 180,
                "population_cell_counts": POPULATION_COUNTS_GEO,
                "population_rows": 60, "valid": True,
            },
        },
    }
    require(validation == expected_validation, "validation.json drift")
    raw_report = (results / "REPORT.md").read_text(encoding="utf-8")
    for needle in ("57,422", "4,590", "6,534", "4,590 author-annotated",
                   "SEAM organoids excluded", "10x 3' v3 single nuclei",
                   "10x 3' v3 whole single cells", "not biological fold-changes",
                   "ambient RNA, doublets, pigment ingestion",
                   "No clump/melanophage-specific annotation",
                   "This is non-detection, not evidence of absent biology.",
                   "no clinical efficacy or safety inference",
                   "do not measure protein, enzyme activity, clinical efficacy, or clinical safety"):
        require(needle in raw_report, f"raw report required text missing: {needle}")
    for limitation in EXPECTED_LIMITATIONS:
        require(limitation in raw_report, "raw report limitation missing")
    assert_no_unsupported_claims(raw_report, "raw REPORT.md")
    validate_raw_report_tables(raw_report, bace, cx_pop, geo_pop, donor_ranges)
    omitted = []
    copied = set(actual_files)
    for item in manifest["artifacts"]:
        rel = item["relative_path"]
        if rel in copied:
            continue
        if rel.startswith("downloads/"):
            reason = "large download or extracted raw matrix; external pin only"
        elif rel == "results/geo_adult_cell_annotations.csv":
            reason = "per-cell annotation table omitted from git; external pin only"
        elif rel == "metadata/geo_combined_iris_rds_tree.json":
            reason = "large RDS metadata tree omitted from git; external pin only"
        elif rel.startswith(("logs/", "env/")) or "__pycache__" in rel:
            reason = "retrieval log/environment/pycache artifact omitted from git; external pin only"
        else:
            reason = "external-only artifact; external pin only"
        omitted.append({"relative_path": rel, "bytes": item["bytes"],
                        "sha256": item["sha256"], "reason": reason})
    omitted.sort(key=lambda item: item["relative_path"])
    return {
        "raw_artifacts": raw_artifacts, "raw_tree": tree_record(raw_dir),
        "manifest": manifest, "cx_summary": cx_summary, "geo_summary": geo_summary,
        "combined": combined, "validation": validation,
        "cx_pop": cx_pop, "geo_pop": geo_pop, "bace": bace_typed,
        "exact_metrics": exact_metrics, "donor_ranges": donor_ranges,
        "donor_zero_detection_counts": donor_zero_counts, "omitted": omitted,
    }


def expected_provenance(data: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema": "reversible-iris-color-change/bace-human-iris-expression-source-provenance/1",
        "external_root": EXTERNAL_ROOT,
        "packet_raw_directory": "analysis/bace-human-iris-expression-raw-2026-12-17",
        "dataset_identifiers": DATASET_IDENTIFIERS,
        "source_urls": SOURCE_URLS,
        "download_hashes": {label: dict(item) for label, item in sorted(DOWNLOAD_PINS.items())},
        "external_manifest": {
            "relative_path": "artifact_manifest.json",
            "bytes": data["raw_artifacts"]["artifact_manifest.json"]["bytes"],
            "sha256": data["raw_artifacts"]["artifact_manifest.json"]["sha256"],
            "sha256_file": data["raw_artifacts"]["artifact_manifest.json.sha256"],
            "recorded_manifest_sha256": data["raw_artifacts"]["artifact_manifest.json"]["sha256"],
        },
        "raw_tree": data["raw_tree"],
        "raw_artifacts": data["raw_artifacts"],
        "external_artifacts_not_copied": data["omitted"],
        "reproduction_script": "analysis/bace-human-iris-expression-raw-2026-12-17/scripts/reproduce.sh",
        "omission_policy": "Raw H5AD/RDS/TAR downloads, extracted GEO matrices, the per-cell annotation table, the large RDS metadata tree, logs, environment metadata and pycache remain external with pinned byte sizes and SHA-256 hashes; compact aggregate tables/JSON/source metadata/scripts are preserved in the raw packet.",
    }


def expected_report(data: dict[str, Any]) -> str:
    cx_summary, geo_summary = data["cx_summary"], data["geo_summary"]
    bace, cx_pop, geo_pop = data["bace"], data["cx_pop"], data["geo_pop"]
    donor_ranges = data["donor_ranges"]
    lines = [
        "# Human iris BACE/pigmentation single-cell expression audit (integrated 2026-12-17)",
        "",
        f"Status: `{STATUS}`",
        "",
        "Research-only transcript count summary; no protein, enzyme function, clinical efficacy, or clinical safety claim. This additive packet preserves the completed external audit as immutable compact aggregate/source artifacts under `analysis/bace-human-iris-expression-raw-2026-12-17` and does not change Wave 15 expanded-donor files or unified `14/85/21` receipt accounting.",
        "",
        "## Scope and denominators",
        "",
        "- **Normal atlas nuclei (CELLxGENE):** collection `63d03351-06be-478e-a0db-f7a653b6b19b`; dataset `9a281de7-cee5-4e80-8584-1929f46f152f`; version `172f5704-8ec1-4f79-bf2c-88fdd19338eb`; `57,422` normal human iris nuclei; 10x 3' v3; four individual donors (`sanes2022_Hu0216`, `sanes2022_Hu0218`, `sanes2022_Hu0220`, `sanes2022_Hu0235`) plus two pooled mixtures (mixtures, not independent biological donors).",
        "- **Native adult whole cells (GSE297613):** DOI `10.1038/s41467-025-65653-8` (PMC12660382); three adult donors aged 50, 64, and 74 (I92=50, I94=64, I91=74); 10x Chromium Single Cell 3' v3; `4,590` author-annotated cells from `6,534` deposited filtered barcodes; SEAM organoid/fetal-model samples excluded.",
        "- Detection = raw UMI count > 0. CP10K = 10,000 × gene count / total raw counts per cell. Mean log1p(CP10K) uses the natural log and includes zeros. Nuclei and whole-cell tracks have different donor composition, processing, depth, and feature universes: their labels and values are not biological fold changes.",
        "",
        "## BACE2 and BACE1 by available population",
        "",
        "Detection values are `detected/n (percent)`; means are log1p(CP10K).",
        "",
        "| Track | Population | n | BACE2 detection | BACE2 mean | BACE1 detection | BACE1 mean |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    labels = {"cellxgene": "Normal atlas nuclei", "geo": "Native adult cells"}
    bace_sorted = sorted(bace, key=lambda row: (row["track"], row["population"], row["gene"]))
    populations = sorted({(row["track"], row["population"], row["n_cells"]) for row in bace_sorted})
    for track_key, population, n_cells in populations:
        pair = {row["gene"]: row for row in bace_sorted
                if row["track"] == track_key and row["population"] == population}
        lines.append(
            f"| {labels[track_key]} | {population} | {n_cells} | "
            f"{pair['BACE2']['n_detected']}/{n_cells} ({100 * pair['BACE2']['detection_fraction']:.2f}%) | "
            f"{pair['BACE2']['mean_log1p_cp10k']:.3f} | "
            f"{pair['BACE1']['n_detected']}/{n_cells} ({100 * pair['BACE1']['detection_fraction']:.2f}%) | "
            f"{pair['BACE1']['mean_log1p_cp10k']:.3f} |"
        )
    lines.extend([
        "",
        "## Melanocytic-stroma 12-gene panel",
        "",
        "The complete 12-gene panel for atlas uveal melanocytes, atlas anterior/posterior pigment epithelium (`Iris_APE`, `Iris_PPE`), and native-adult `M-Str` is preserved in `results/combined_key_findings.json` and the population CSV files; all off-target population tables are preserved in the raw CSVs.",
        "",
        "| Track | Population | Gene | Detection | Mean CP10K | Mean log1p(CP10K) |",
        "|---|---|---|---:|---:|---:|",
    ])
    for track_key, population, rows in (
        ("cellxgene", "Uveal_Melanocyte", [r for r in cx_pop if r["population"] == "Uveal_Melanocyte"]),
        ("geo", "M-Str", [r for r in geo_pop if r["population"] == "M-Str"]),
    ):
        by_gene = {row["gene"]: row for row in rows}
        for gene in GENES:
            row = by_gene[gene]
            lines.append(
                f"| {labels[track_key]} | {population} | {gene} | "
                f"{row['n_detected']}/{row['n_cells']} ({100 * row['detection_fraction']:.2f}%) | "
                f"{row['mean_cp10k']:.3f} | {row['mean_log1p_cp10k']:.3f} |"
            )
    lines.extend([
        "",
        "## Individually resolved stromal-melanocyte donor ranges",
        "",
        "| Track | Gene | Donor cell counts | Detection range | Mean log1p(CP10K) range |",
        "|---|---|---|---:|---:|",
    ])
    for label, genes in donor_ranges.items():
        for gene in ("BACE2", "BACE1"):
            values = genes[gene]
            counts = "; ".join(f"{donor}={count}"
                               for donor, count in sorted(values["donor_cell_counts"].items()))
            lines.append(
                f"| {label} | {gene} | {counts} | "
                f"{100 * values['detection_fraction_min']:.2f}%–{100 * values['detection_fraction_max']:.2f}% | "
                f"{values['mean_log1p_cp10k_min']:.3f}–{values['mean_log1p_cp10k_max']:.3f} |"
            )
    lines.extend(["", "## Exact population-level zero-detection rows", ""])
    zero_rows = sorted(data["combined"]["zero_detection_population_gene_rows"],
                       key=lambda row: (row["track"], row["population"], row["gene"]))
    for row in zero_rows:
        lines.append(
            f"- {row['source']} / {row['population']} / {row['gene']}: "
            f"{row['n_detected']}/{row['n_cells']}. This is non-detection, not evidence of absent biology."
        )
    donor_zeros = data["donor_zero_detection_counts"]
    lines.append(
        f"Additional donor-level zero-detection rows: {donor_zeros['cellxgene']} atlas and {donor_zeros['geo']} adult; "
        "each is non-detection only (raw count = 0) and not evidence of absent biology."
    )
    lines.extend(["", "## Limitations", ""])
    lines.extend(f"- {item}" for item in EXPECTED_LIMITATIONS)
    lines.extend(["", "## Interpretation boundaries", ""])
    lines.extend(f"- {item}" for item in INTERPRETATION_LIMITS)
    lines.extend([
        "",
        "## Claim boundary",
        "",
        f"**{CLAIM_BOUNDARY}**",
        "",
        "## Sources and packet layout",
        "",
        f"- CELLxGENE collection: {SOURCE_URLS['cellxgene_collection']}",
        f"- Normal iris dataset version: `{DATASET_IDENTIFIERS['cellxgene_iris_dataset_version']}`; download URL and SHA-256 are pinned in `source_provenance.json` and `artifact_manifest.json`.",
        "- Native adult article: https://pmc.ncbi.nlm.nih.gov/articles/PMC12660382/ ; DOI `10.1038/s41467-025-65653-8`; GEO `GSE297613`; BioProject `PRJNA1265260`.",
        "- Direct PMC HTML returned a reCAPTCHA and Nature returned an authentication redirect (not followed); full JATS XML: https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12660382/fullTextXML",
        "- Immutable compact aggregates/source metadata/scripts: `analysis/bace-human-iris-expression-raw-2026-12-17` (external manifest and download hashes in `artifact_manifest.json` and `artifact_manifest.json.sha256`).",
        "- Derived receipt/provenance/report: `analysis/bace-human-iris-expression-run-2026-12-17`.",
    ])
    return "\n".join(lines) + "\n"


def validate_public_documentation(repo_root: Path, expected_receipt_sha256: str | None = None) -> None:
    root = repo_root.resolve()
    root_readme = root / "README.md"
    analysis_readme = root / "analysis" / "README.md"
    workflow = root / WORKFLOW
    report = root / "analysis" / "bace-human-iris-expression-run-2026-12-17" / "HUMAN_IRIS_EXPRESSION_AUDIT.md"
    for path in [root_readme, analysis_readme, workflow, report]:
        require(path.is_file() and path.stat().st_size > 0,
                f"required public documentation/link target missing: {path}")
    root_text = root_readme.read_text(encoding="utf-8")
    analysis_text = analysis_readme.read_text(encoding="utf-8")
    workflow_text = workflow.read_text(encoding="utf-8")
    require("(analysis/bace-human-iris-expression-run-2026-12-17/HUMAN_IRIS_EXPRESSION_AUDIT.md)" in root_text,
            "root README human iris expression report link drift")
    require("(bace-human-iris-expression-run-2026-12-17/HUMAN_IRIS_EXPRESSION_AUDIT.md)" in analysis_text,
            "analysis README human iris expression report link drift")
    key_strings = ["57,422", "4,590", "6,534", "17,811", "3,803", "65.11%", "9.16%",
                   "84.33%", "38.52%", "13.91%", "99.26%", "14/85/21"]
    require(all(text in root_text for text in key_strings + ["no clinical", "additive", "human iris"]),
            "root README human iris expression claim boundaries drift")
    require(all(text in analysis_text for text in key_strings + ["no clinical", "additive", "human iris"]),
            "analysis README human iris expression claim boundaries drift")
    analysis_pins = re.findall(
        r"analysis/verify_bace_human_iris_expression\.py\s*\\?\s*--receipt-sha256 ([0-9a-f]{64})",
        analysis_text)
    commands = re.findall(
        r"(?m)^[ \t]*run:[ \t]*(python -B analysis/verify_bace_human_iris_expression\.py --receipt-sha256 ([0-9a-f]{64}) --json)[ \t]*$",
        workflow_text)
    tests = re.findall(
        r"(?m)^[ \t]*run:[ \t]*(python -B -m unittest analysis\.test_bace_human_iris_expression -v)[ \t]*$",
        workflow_text)
    unified_commands = re.findall(
        r"(?m)^[ \t]*run:[ \t]*python -B analysis/verify_wave_receipts\.py --check-explorer --json[ \t]*$",
        workflow_text)
    unified_tests = re.findall(
        r"(?m)^[ \t]*run:[ \t]*python -B -m unittest analysis\.test_verify_wave_receipts -v[ \t]*$",
        workflow_text)
    require(len(commands) == len(tests) == len(unified_commands) == len(unified_tests) == 1,
            "CI must contain unique human iris expression verification/test and unified verification/test lanes")
    require(len(analysis_pins) == 1 and analysis_pins[0] == commands[0][1],
            "analysis README/CI receipt pin agreement drift")
    if expected_receipt_sha256 is not None:
        require(analysis_pins[0] == expected_receipt_sha256,
                "external receipt SHA does not match analysis README/CI pin")
    require("analysis.test_bace_human_iris_expression" in analysis_text
            and f"branches: [main, {BRANCH}]" in workflow_text and "PENDING" not in workflow_text,
            "public test/CI branch/pin drift")
    assert_no_unsupported_claims(root_text, "root README")
    assert_no_unsupported_claims(analysis_text, "analysis README")
    assert_no_unsupported_claims(report.read_text(encoding="utf-8"), "derived report")


def verify_dossier(
    dossier: Path = DEFAULT_DOSSIER,
    raw_dir: Path = DEFAULT_RAW,
    repo_root: Path = REPO_ROOT,
    expected_receipt_sha256: str | None = None,
    *,
    validate_docs: bool = True,
) -> dict[str, Any]:
    dossier = dossier.resolve()
    receipt_path = dossier / "receipt.json"
    require(receipt_path.is_file(), f"receipt missing: {receipt_path}")
    receipt_sha = sha(receipt_path)
    if expected_receipt_sha256 is not None:
        require(valid_hash(expected_receipt_sha256),
                "expected receipt SHA-256 must be 64 lowercase hexadecimal characters")
        require(receipt_sha == expected_receipt_sha256, "receipt SHA-256 mismatch")
    receipt = load_strict(receipt_path)
    require(isinstance(receipt, dict) and set(receipt) == RECEIPT_KEYS,
            "receipt top-level schema/keys drift")
    require(receipt["schema"] == "reversible-iris-color-change/bace-human-iris-expression-receipt/1"
            and receipt["packet"] == PACKET and receipt["date"] == DATE
            and receipt["base_commit"] == BASE_COMMIT and receipt["branch"] == BRANCH
            and receipt["status"] == STATUS and receipt["external_root"] == EXTERNAL_ROOT,
            "receipt identity/status drift")
    expected_inventory = RUN_FILES | {"receipt.json"}
    actual_files = {path.relative_to(dossier).as_posix() for path in dossier.rglob("*") if path.is_file()}
    require(actual_files == expected_inventory, "run directory file inventory drift")
    require(receipt["expected_file_inventory"] == sorted(RUN_FILES)
            and set(receipt["outputs"]) == RUN_FILES, "receipt inventory drift")
    for relative, spec in receipt["outputs"].items():
        path = (dossier / relative).resolve()
        require(relative and not relative.startswith("/") and ".." not in Path(relative).parts
                and path.is_relative_to(dossier) and path.is_file() and path.stat().st_size > 0
                and spec == meta(path), f"missing/empty/hash-drift output: {relative}")
    require(set(receipt["analysis_sources"]) == SOURCE_SCRIPTS, "analysis source inventory drift")
    for relative, digest in receipt["analysis_sources"].items():
        path = (repo_root / relative).resolve()
        require(path.is_file() and valid_hash(digest) and sha(path) == digest,
                f"analysis source hash drift: {relative}")
    data = derive_raw(raw_dir)
    require(receipt["dataset_identifiers"] == DATASET_IDENTIFIERS
            and receipt["source_urls"] == SOURCE_URLS
            and receipt["download_hashes"] == {label: dict(item) for label, item in sorted(DOWNLOAD_PINS.items())},
            "receipt source identity/download pin drift")
    require(receipt["raw_tree"] == data["raw_tree"] == RAW_TREE,
            "receipt raw tree drift")
    require(receipt["raw_artifacts"] == data["raw_artifacts"],
            "receipt raw artifact pins drift")
    require(receipt["denominators"] == {
        "normal_atlas_nuclei": 57422,
        "normal_atlas_individual_donors": 4,
        "normal_atlas_pooled_mixtures": 2,
        "native_adult_annotated_cells": 4590,
        "native_adult_deposited_filtered_barcodes": 6534,
        "native_adult_individual_donors": 3,
        "native_adult_donor_ages": ["50", "64", "74"],
        "normal_atlas_assay": data["cx_summary"]["assay"],
        "normal_atlas_suspension_type": data["cx_summary"]["suspension_type"],
        "native_adult_assay": data["geo_summary"]["assay"],
        "native_adult_suspension_type": "single cell",
    }, "receipt denominators drift")
    require(receipt["population_counts"] == {
        "cellxgene": POPULATION_COUNTS_CELLXGENE, "geo": POPULATION_COUNTS_GEO},
        "receipt population counts drift")
    require(receipt["donor_label_cell_counts"] == DONOR_LABEL_CELL_COUNTS_CELLXGENE,
            "receipt donor label counts drift")
    require(receipt["gene_panel"] == GENES and receipt["feature_mapping"] == FEATURE_MAPPING,
            "receipt gene panel/feature mapping drift")
    require(receipt["exact_metrics"] == data["exact_metrics"], "receipt exact metrics drift")
    require(receipt["donor_ranges"] == data["donor_ranges"], "receipt donor ranges drift")
    expected_zero = [
        {"track": row["track"], "population": row["population"], "gene": row["gene"],
         "n_detected": row["n_detected"], "n_cells": row["n_cells"]}
        for row in sorted(data["combined"]["zero_detection_population_gene_rows"],
                          key=lambda r: (r["track"], r["population"], r["gene"]))
    ]
    require(receipt["zero_detection_rows"] == expected_zero and len(expected_zero) == 5,
            "receipt zero-detection rows drift")
    require(receipt["limitations"] == EXPECTED_LIMITATIONS, "receipt limitations drift")
    require(receipt["interpretation_limits"] == INTERPRETATION_LIMITS,
            "receipt interpretation limits drift")
    require(receipt["claim_boundary"] == CLAIM_BOUNDARY, "receipt claim boundary drift")
    require(receipt["claim_flags"] == CLAIM_FLAGS, "receipt claim flags drift")
    require(receipt["validation_status"] == "PASS", "receipt validation status drift")
    require(receipt["unified_wave_accounting"] == {
        "additive_human_iris_expression_receipt": True,
        "included_in_unified_numerical_wave_count": False,
        "existing_unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
        "unified_wave_receipt_counts_modified": False,
        "wave15_expanded_donor_files_modified": False,
    }, "receipt unified accounting drift")
    donor_dir = (repo_root / EXPECTED_EXPANDED_DONOR_RUN_PATH).resolve()
    require(donor_dir.is_dir() and sha(donor_dir / "receipt.json") == EXPECTED_EXPANDED_DONOR_RECEIPT_SHA256,
            "wave15 expanded-donor receipt SHA preservation drift")
    require(tree_record(donor_dir) == EXPECTED_EXPANDED_DONOR_TREE,
            "wave15 expanded-donor tree preservation drift")
    require(receipt["wave15_preservation"] == PRESERVATION_RECORD,
            "receipt wave15 preservation drift")
    provenance_path = dossier / "source_provenance.json"
    expected_prov = expected_provenance(data)
    require(load_strict(provenance_path) == expected_prov,
            "independently rederived source provenance drift")
    report_text = (dossier / "HUMAN_IRIS_EXPRESSION_AUDIT.md").read_text(encoding="utf-8")
    expected = expected_report(data)
    require(report_text == expected, "independently rederived canonical report drift")
    require(STATUS in report_text and CLAIM_BOUNDARY in report_text, "report boundary drift")
    for needed in ("57,422", "4,590", "6,534", "17811", "3803", "65.11%", "9.16%",
                   "84.33%", "38.52%", "13.91%", "99.26%", "not biological fold changes",
                   "Donor imbalance is large", "ambient RNA, doublets, pigment ingestion",
                   "Clump/melanophage cells are not separately annotated",
                   "not substitutes for adult anterior stroma",
                   "Zero detection is non-detection only",
                   "## Exact population-level zero-detection rows",
                   "Additional donor-level zero-detection rows: 42 atlas and 35 adult",
                   "not evidence of absent biology",
                   "no protein, enzyme activity or function", "clinical efficacy, or clinical safety claim", "14/85/21"):
        require(needed in report_text, f"derived report required statement missing: {needed}")
    assert_no_unsupported_claims(report_text, "derived report")
    if validate_docs:
        validate_public_documentation(repo_root, expected_receipt_sha256)
    return {
        "ok": True,
        "receipt_sha256": receipt_sha,
        "status": STATUS,
        "raw_files_verified": len(RAW_FILE_PINS),
        "outputs_verified": len(RUN_FILES),
        "population_counts_verified": 14,
        "exact_metrics_verified": 24,
        "donor_ranges_verified": 4,
        "donor_heterogeneity_genes_verified": 24,
        "zero_detection_rows_verified": 5,
        "limitations_verified": len(EXPECTED_LIMITATIONS),
        "interpretation_limits_verified": len(INTERPRETATION_LIMITS),
        "no_clinical_claims": True,
        "unified_counts_expected": {"runs": 14, "outputs": 85, "tracked_input_pins": 21},
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dossier", type=Path, default=DEFAULT_DOSSIER)
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW)
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    parser.add_argument("--receipt-sha256", required=True)
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = verify_dossier(
            dossier=args.dossier,
            raw_dir=args.raw_dir,
            repo_root=args.repo_root,
            expected_receipt_sha256=args.receipt_sha256,
        )
    except (ValueError, OSError, json.JSONDecodeError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, indent=2) if args.json else f"ERROR: {exc}")
        return 1
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
