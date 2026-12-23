# Bounded Research Desk raw artifacts

These files preserve the completed campaign's raw content except for deterministic email-only redaction needed to keep addresses out of committed artifacts. `index.json` records every copied path, run ID, original/stored SHA-256 and byte counts, redaction status, and supported conclusion; the original source hashes also remain in `../desk-run-index.json`. No credentials, keys, or host-specific absolute paths were added. Raw bibliographic records are not biological validation, and title-only records are not efficacy evidence.

## Included structure runs

- Successful compounds: lanabecestat `ad83e8c66a0446b3a9528ea2a85667d3`; ML233 `9fa235f588f147d197d98b8ee6e224a5`; T1 `b5f9b2c673f746dbb6d9cc8701a29184`; alpha-methyl-DL-tyrosine `2f8c64b146a44a58b6b8350aff5d6f3b`; neferine `b8fd498e3c0d46ba820205acae1d6056`; liensinine `a3891fc0c618425bb4489102c42ca411`; methimazole `61fecc7450054f7cbdb1f81cde28cd63`.
- Neighbors: lanabecestat `274cf70ee7c34f14b141da1304324215` (12 rows); T1 `34ac06f9e55e49bfb5e4c3fc03d80999` (13); neferine `e5b074812fa44eeeae46c6930d1b6ca0` (13).

Each structure-run directory includes its manifest and every manifest-listed output, including raw PubChem identity/structure records, returned PNG structures, result descriptors, parameters, completion status, and original submission metadata. The six failed RDKit-default-runtime compound jobs remain separately represented in `../desk-run-index.json`; their failures are not converted into resolved identities or descriptors.

## Included search runs

- BACE2/lanabecestat mechanism and selectivity: `9cbd8476c3264709b68948e1c6da02ef`, `09be28d9858b4cfb871793e02947c8fa`, `4280315ae1c94865867d22c738815ce6`.
- Human oral exposure, trials and PK: `c091be12fe1e45c2bc405e10509b1917`, `c6fa8a643a0448a18a7e528c0f7c5c89`, `de07c41624d543afafc848f9fd01b0e7`.
- Alpha-methyl-DL-tyrosine eye drops/uveal cells: `aec16a6c7fd74a6abe90b17a5662d22a`.
- ML233 and systemic-exposure follow-up: `64cc0badf9134c79a446594145f851f1`, `653fb6e73a7f4325b2fd4a327243bffb`.
- T1 and systemic-PK follow-up: `0f8a00755ca349b394b8c33cdaad2e65`, `951a11d418314f1a9261cf2fdec59ecd`.
- Melanophagy and empty systemic-PK follow-up: `2b9f65e801d34d77b959c1a6d3a56632`, `717e5685c2aa47d78028e4006dbeb520`.
- Moxifloxacin iris injury: `10f394b9b5c34e4ea1287d5c23a1242d`.
- Glutathione route/safety: `b2e4e895632d417e9c5521df7f61b89d`.
- Hydroquinone oral disposition/toxicity: `e7b46ef9a1da4ef69ab6b8586f540beb`.
- Methimazole topical study and systemic toxicity: `1602f4db48124a5f9f26f39cf15a8ec9`, `83cf96e3d0d743e19b5598ed75a671f4`.
- Nitisinone human pilot/direction: `f3e3dc2c79c141d3a2a5e6cb0724151f`.
- Imatinib pigment liability: `521bfe9682814f58b3a57a60dc2bc07b`.
- Tranexamic-acid systemic route/safety: `1994e9d2c23d44b9b9f6692748728626`.
- Zinc retinal biology/no iris case: `375977bd172940cdb47bdc63b3f403be`.
- KT-939/thiamidol assay controls and zero-hit ocular follow-up: `d59cba83fe3c4511a0ed8dc76ca73ef1`, `745cb2961cbe4d5ebc70c7bf2638d0ab`, `9f2b2952057746738ff74ac8336212f1`.

For each search, only `manifest.json`, `result.json`, and provider artifacts are included. This selected set of 25 searches is deliberately bounded rather than a dump of all 75 searches. Provider counts/errors and the full 91-run inventory remain in `../desk-run-index.json`.

No structural neighbor inherits a parent's biological activity, oral exposure, safety, reversibility, or iris selectivity. No analog row is promoted beyond `unreviewed_structural_neighbor` unless it is the exact parent reference row.
