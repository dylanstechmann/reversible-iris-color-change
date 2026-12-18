# Compact BACE2 new-donor raw-mmCIF review

Scope: exactly 11 entries and 20 receptor chains; model 1; standard amino-acid heavy atoms; zero occupancy unobserved; altlocs separate. Full per-atom occupancies, B factors, mappings, inventories, contacts, source text and sequences are in review_ledger.json/source_provenance.json/full_construct_mappings.json.

## Source/provenance

All methods are X-RAY DIFFRACTION. URLs are exactly https://files.rcsb.org/download/PDB.cif; all returned HTTP 200 with zero redirects and no source/revision substitution.

|PDB|Title|Resolution A|Deposited|Current revision|Retrieved UTC|Bytes|SHA-256|Entity sequence aa / SHA-256|
|---|---|---:|---|---|---|---:|---|---|
|2EWY|Crystal structure of human BACE2 in complex with a hydroxyethylenamine transition-state inhibitor|3.1|2005-11-07|1.4 @ 2024-11-20|2026-12-18T10:22:48.550291Z|1227051|`3974990f732acdcdb9f3af36eb604f249f00201d7604edda5f5fde5eef11417a`|383 / `2a5c89440008197e02b6550b3304a8a035dc30bebb18b72900353fe42032c33d`|
|3ZKG|BACE2 MUTANT APO STRUCTURE|1.9|2013-01-23|1.3 @ 2024-11-06|2026-12-18T10:22:49.303269Z|648876|`1638ff0acf50f536014aa7235a4994f2967ff045bde1693b85847bf093a66c43`|386 / `e83ff3ad6a14bd02a205e021cf82a6062e172f84760cb0b265cbf157f4cdf119`|
|3ZKI|BACE2 MUTANT STRUCTURE WITH LIGAND|2.4|2013-01-23|1.3 @ 2024-11-20|2026-12-18T10:22:49.931234Z|655393|`0713fde42d23b2b9610aecfd34e838ed25e31336b77147f41f30bf72534500dd`|386 / `e83ff3ad6a14bd02a205e021cf82a6062e172f84760cb0b265cbf157f4cdf119`|
|3ZKQ|BACE2 XAPERONE COMPLEX|1.51|2013-01-24|1.3 @ 2024-11-20|2026-12-18T10:22:50.093103Z|490411|`173592bd96890144653dc043b6073c3af23cd5c1348777a3fd470855767889c0`|386 / `2a01be4427f54320a69b172ef64d60ad1e5c2e107d68dadd8308bccb9d272138`|
|3ZKS|BACE2 XAPERONE COMPLEX WITH INHIBITOR|2.11|2013-01-24|1.3 @ 2024-11-20|2026-12-18T10:22:50.501267Z|438411|`c7ed1216ede8eba4de5a7324e42772ebda6e29c42117248724bcba2084c15846`|386 / `2a01be4427f54320a69b172ef64d60ad1e5c2e107d68dadd8308bccb9d272138`|
|3ZKX|TERNARY BACE2 XAPERONE COMPLEX|2.37|2013-01-25|1.3 @ 2024-11-20|2026-12-18T10:22:51.007125Z|942616|`adf9bb85f69275e6b5ca679af6638209274df55702d98802c906efe8dd0699bc`|386 / `e83ff3ad6a14bd02a205e021cf82a6062e172f84760cb0b265cbf157f4cdf119`|
|3ZL7|BACE2 FYNOMER COMPLEX|3.2|2013-01-28|1.3 @ 2024-11-13|2026-12-18T10:22:51.392876Z|386993|`a4554060f997ecdfb41f696690e7cd8c76f45db96f4520b821b1098dba7b2121`|386 / `e83ff3ad6a14bd02a205e021cf82a6062e172f84760cb0b265cbf157f4cdf119`|
|3ZLQ|BACE2 XAPERONE COMPLEX|2.1|2013-02-04|1.3 @ 2024-10-23|2026-12-18T10:22:51.852299Z|1441040|`0081da62db66f8142b75c965b5d845ffe73f86c0617e8b2c1f25d408fdb263a9`|386 / `e83ff3ad6a14bd02a205e021cf82a6062e172f84760cb0b265cbf157f4cdf119`|
|4BEL|BACE2 XAPERONE COMPLEX|1.85|2013-03-11|1.3 @ 2024-10-16|2026-12-18T10:22:52.238447Z|874894|`a2f41f8021363abd43d104af171e723af60bb3d3230f980593bfaf2e64af1837`|386 / `2a01be4427f54320a69b172ef64d60ad1e5c2e107d68dadd8308bccb9d272138`|
|6UJ0|Unbound BACE2 mutant structure|2.15|2019-10-01|1.3 @ 2024-10-23|2026-12-18T10:22:52.934798Z|714395|`a4fa898ff198a0db62961371aef2e6bc2f439fde92968f801eeb91466d158ff7`|460 / `62a6bdfe2ca3e2b3dac6559816c1b8f9f12b07f234f78d79a0180b1560b43b02`|
|6UJ1|BACE2 mutant in complex with a macrocyclic compound|3.03|2019-10-02|1.3 @ 2024-11-06|2026-12-18T10:22:53.412682Z|712357|`f48707c8bf1458f0d56d7b7a97b6490f1a45e3cea0dc35ee436d3fb1813b9672`|460 / `62a6bdfe2ca3e2b3dac6559816c1b8f9f12b07f234f78d79a0180b1560b43b02`|

Full entity sequences (one-letter and three-letter), full revision histories, response headers and raw bytes are retained. Retrieval failures: none. Scientific mapping/provenance failures: none.

## Twenty-chain coverage

Complete-residue lists use 7D5B author numbering. Distances are positive-occupancy, same-chain, same-separate-state heavy-atom minima; contacts4.5 is the pairwise count for the listed closest state. Bmax/atoms>=80 is context, not a cutoff.

|PDB chain|Classification|P176-T182 complete|G179-T182 complete|Positive segment residues|A175 flank|A183 flank|Segment Bmax / atoms>=80|
|---|---|---|---|---|---|---|---:|
|2EWY A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[1.0]; Bmax=70.0; atoms>=80=0; distance=NA|— / 0|
|2EWY B|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[1.0]; Bmax=70.0; atoms>=80=0; distance=NA|— / 0|
|2EWY C|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[1.0]; Bmax=70.0; atoms>=80=0; distance=NA|— / 0|
|2EWY D|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[1.0]; Bmax=70.0; atoms>=80=0; distance=NA|— / 0|
|3ZKG A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[0.5]; Bmax=30.11; atoms>=80=0; distance=NA|— / 0|
|3ZKG B|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[0.5]; Bmax=32.6; atoms>=80=0; distance=NA|— / 0|
|3ZKI A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[0.5]; Bmax=35.39; atoms>=80=0; distance=NA|— / 0|
|3ZKI B|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[0.5]; Bmax=44.54; atoms>=80=0; distance=NA|— / 0|
|3ZKQ A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|3ZKS A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|3ZKX A|no_mapped_coverage|—|—|—|complete=blank; occ=[1.0]; Bmax=158.04; atoms>=80=8; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|3ZL7 A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=blank; occ=[1.0]; Bmax=87.04; atoms>=80=2; distance=NA|— / 0|
|3ZLQ A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|3ZLQ B|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|4BEL A|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|4BEL B|no_mapped_coverage|—|—|—|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|— / 0|
|6UJ0 A|fragment_only|[176, 177, 178]|—|[176, 177, 178]|complete=blank; occ=[1.0]; Bmax=63.94; atoms>=80=0; min=1.3229A (blank); contacts4.5=28|complete=blank; occ=[1.0]; Bmax=88.72; atoms>=80=3; min=10.5107A (blank); contacts4.5=0|77.42 / 0|
|6UJ0 B|fragment_only|[176, 177]|—|[176, 177]|complete=blank; occ=[1.0]; Bmax=73.42; atoms>=80=0; min=1.3331A (blank); contacts4.5=29|complete=none; occ=[]; Bmax=None; atoms>=80=0; distance=NA|81.62 / 3|
|6UJ1 A|fragment_only|[176, 181, 182]|[181, 182]|[176, 181, 182]|complete=blank; occ=[1.0]; Bmax=169.93502; atoms>=80=8; min=1.3486A (blank); contacts4.5=27|complete=blank; occ=[1.0]; Bmax=163.49258; atoms>=80=8; min=1.3287A (blank); contacts4.5=24|160.19091 / 18|
|6UJ1 B|no_mapped_coverage|—|—|—|complete=blank; occ=[1.0]; Bmax=126.15407; atoms>=80=8; distance=NA|complete=blank; occ=[1.0]; Bmax=167.70584; atoms>=80=8; distance=NA|— / 0|

Across all 180 target chain-residues: nonblank-altloc residue records = 0; zero-occupancy standard-heavy records = 0. No A+B or cross-altloc union was used. All observed P176-T182 segment atoms have occupancy 1.0; A183 is complete but at occupancy 0.5 in 3ZKG A/B and 3ZKI A/B, without occupancy promotion.

Atom-complete P176-T182 candidates: none. G179-T182 complete chains: none.

## Explicit mapping for every hit

Notation A<target author>/TL<target label>=target identity>DL<donor label>/DA<donor author>/donor identity. Every entry below covers A175,A176,A177,A178,A179,A180,A181,A182,A183 in order.

|PDB chain|A175-A183 mapping|
|---|---|
|2EWY A|A175/TL163=LEU>DL160/DA175/LEU ; A176/TL164=PRO>DL161/DA176/PRO ; A177/TL165=VAL>DL162/DA177/VAL ; A178/TL166=ALA>DL163/DA178/ALA ; A179/TL167=GLY>DL164/DA179/GLY ; A180/TL168=SER>DL165/DA180/SER ; A181/TL169=GLY>DL166/DA181/GLY ; A182/TL170=THR>DL167/DA182/THR ; A183/TL171=ASN>DL168/DA183/ASN|
|2EWY B|A175/TL163=LEU>DL160/DA175/LEU ; A176/TL164=PRO>DL161/DA176/PRO ; A177/TL165=VAL>DL162/DA177/VAL ; A178/TL166=ALA>DL163/DA178/ALA ; A179/TL167=GLY>DL164/DA179/GLY ; A180/TL168=SER>DL165/DA180/SER ; A181/TL169=GLY>DL166/DA181/GLY ; A182/TL170=THR>DL167/DA182/THR ; A183/TL171=ASN>DL168/DA183/ASN|
|2EWY C|A175/TL163=LEU>DL160/DA175/LEU ; A176/TL164=PRO>DL161/DA176/PRO ; A177/TL165=VAL>DL162/DA177/VAL ; A178/TL166=ALA>DL163/DA178/ALA ; A179/TL167=GLY>DL164/DA179/GLY ; A180/TL168=SER>DL165/DA180/SER ; A181/TL169=GLY>DL166/DA181/GLY ; A182/TL170=THR>DL167/DA182/THR ; A183/TL171=ASN>DL168/DA183/ASN|
|2EWY D|A175/TL163=LEU>DL160/DA175/LEU ; A176/TL164=PRO>DL161/DA176/PRO ; A177/TL165=VAL>DL162/DA177/VAL ; A178/TL166=ALA>DL163/DA178/ALA ; A179/TL167=GLY>DL164/DA179/GLY ; A180/TL168=SER>DL165/DA180/SER ; A181/TL169=GLY>DL166/DA181/GLY ; A182/TL170=THR>DL167/DA182/THR ; A183/TL171=ASN>DL168/DA183/ASN|
|3ZKG A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZKG B|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZKI A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZKI B|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZKQ A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZKS A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZKX A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZL7 A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZLQ A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|3ZLQ B|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|4BEL A|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|4BEL B|A175/TL163=LEU>DL163/DA175/LEU ; A176/TL164=PRO>DL164/DA176/PRO ; A177/TL165=VAL>DL165/DA177/VAL ; A178/TL166=ALA>DL166/DA178/ALA ; A179/TL167=GLY>DL167/DA179/GLY ; A180/TL168=SER>DL168/DA180/SER ; A181/TL169=GLY>DL169/DA181/GLY ; A182/TL170=THR>DL170/DA182/THR ; A183/TL171=ASN>DL171/DA183/ASN|
|6UJ0 A|A175/TL163=LEU>DL237/DA175/LEU ; A176/TL164=PRO>DL238/DA176/PRO ; A177/TL165=VAL>DL239/DA177/VAL ; A178/TL166=ALA>DL240/DA178/ALA ; A179/TL167=GLY>DL241/DA179/GLY ; A180/TL168=SER>DL242/DA180/SER ; A181/TL169=GLY>DL243/DA181/GLY ; A182/TL170=THR>DL244/DA182/THR ; A183/TL171=ASN>DL245/DA183/ASN|
|6UJ0 B|A175/TL163=LEU>DL237/DA175/LEU ; A176/TL164=PRO>DL238/DA176/PRO ; A177/TL165=VAL>DL239/DA177/VAL ; A178/TL166=ALA>DL240/DA178/ALA ; A179/TL167=GLY>DL241/DA179/GLY ; A180/TL168=SER>DL242/DA180/SER ; A181/TL169=GLY>DL243/DA181/GLY ; A182/TL170=THR>DL244/DA182/THR ; A183/TL171=ASN>DL245/DA183/ASN|
|6UJ1 A|A175/TL163=LEU>DL237/DA175/LEU ; A176/TL164=PRO>DL238/DA176/PRO ; A177/TL165=VAL>DL239/DA177/VAL ; A178/TL166=ALA>DL240/DA178/ALA ; A179/TL167=GLY>DL241/DA179/GLY ; A180/TL168=SER>DL242/DA180/SER ; A181/TL169=GLY>DL243/DA181/GLY ; A182/TL170=THR>DL244/DA182/THR ; A183/TL171=ASN>DL245/DA183/ASN|
|6UJ1 B|A175/TL163=LEU>DL237/DA175/LEU ; A176/TL164=PRO>DL238/DA176/PRO ; A177/TL165=VAL>DL239/DA177/VAL ; A178/TL166=ALA>DL240/DA178/ALA ; A179/TL167=GLY>DL241/DA179/GLY ; A180/TL168=SER>DL242/DA180/SER ; A181/TL169=GLY>DL243/DA181/GLY ; A182/TL170=THR>DL244/DA182/THR ; A183/TL171=ASN>DL245/DA183/ASN|

## Entry inventory and chain asymmetry

|PDB|Construct/mutation|Helper polymer chains|Nonwater hetero by author chain|Water residues by receptor chain|Asymmetry summary|
|---|---|---|---|---|---|
|2EWY|length=383; substitution(s)=0; gap(s)=3; entity mutation=none recorded|none|A:DBO(38 heavy, occ=[1.0]); B:DBO(38 heavy, occ=[1.0]); C:DBO(38 heavy, occ=[1.0]); D:DBO(38 heavy, occ=[1.0])|A:34; B:32; C:34; D:34|any_asymmetry=True; pairwise details in ledger|
|3ZKG|length=386; substitution(s)=1; gap(s)=0; entity mutation=YES|none|A:B3P(19 heavy, occ=[1.0])|A:199; B:103|any_asymmetry=True; pairwise details in ledger|
|3ZKI|length=386; substitution(s)=1; gap(s)=0; entity mutation=YES|none|A:WZV(31 heavy, occ=[1.0]); B:WZV(31 heavy, occ=[1.0])|A:173; B:75|any_asymmetry=True; pairwise details in ledger|
|3ZKQ|length=386; substitution(s)=0; gap(s)=0; entity mutation=none recorded|Xaperone entity 2 chains D (122 aa)|A:B3P(19 heavy, occ=[1.0]); A:CL(1 heavy, occ=[1.0])|A:296|single chain|
|3ZKS|length=386; substitution(s)=0; gap(s)=0; entity mutation=none recorded|Xaperone entity 2 chains D (122 aa)|A:WZV(31 heavy, occ=[1.0])|A:108|single chain|
|3ZKX|length=386; substitution(s)=1; gap(s)=0; entity mutation=YES|Xaperone entity 2 chains B (122 aa); Xaperone entity 3 chains C (122 aa)|B:CL(1 heavy, occ=[1.0]); B:DMS(4 heavy, occ=[1.0])|A:202|single chain|
|3ZL7|length=386; substitution(s)=1; gap(s)=0; entity mutation=YES|Fynomer entity 2 chains C (88 aa)|none|A:18|single chain|
|3ZLQ|length=386; substitution(s)=1; gap(s)=0; entity mutation=YES|Xaperone entity 2 chains C,D (122 aa)|A:6T9(29 heavy, occ=[1.0]); B:6T9(29 heavy, occ=[1.0])|A:74; B:51|any_asymmetry=True; pairwise details in ledger|
|4BEL|length=386; substitution(s)=0; gap(s)=0; entity mutation=none recorded|Xaperone entity 2 chains D,E (122 aa)|A:CL(1 heavy, occ=[1.0]); A:B3P(19 heavy, occ=[0.7]); B:B3P(19 heavy, occ=[1.0])|A:210; B:212|any_asymmetry=True; pairwise details in ledger|
|6UJ0|length=460; substitution(s)=1; gap(s)=74; entity mutation=E269A|unidentified_polypeptide entity 2 chains C,D (7 aa)|none|A:99; B:71|any_asymmetry=True; pairwise details in ledger|
|6UJ1|length=460; substitution(s)=1; gap(s)=74; entity mutation=E269A|none|A:L3M(44 heavy, occ=[1.0]); B:L3M(44 heavy, occ=[1.0])|A:0; B:0|any_asymmetry=True; pairwise details in ledger|

## Boundaries and next step

No 66F and no Fab was found in these 11 entries. Exact chemical names, hetero atom counts, water residue IDs, title-vs-deposited ligand state, and pairwise asymmetry are in review_ledger.json.

No generated models, predictions, refinement, coordinate transfer, docking, eligible states, biological advancement, blocker clearance, or redocking-gate change. Wave13 remains 19/19 blockers; model accounting remains 10/30 consumed and 20 remaining.

Recommended next safe step: retain this read-only evidence. Seek separate authorization before any modeling/coordinate transfer, with independent geometry/native-like validation; no donor is promoted to docking eligibility.
