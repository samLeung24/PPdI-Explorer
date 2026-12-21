// Read the normalized e-Drug3D records from build_drug_structures.py.
const fs = require("node:fs");
const initRDKit = require("@rdkit/rdkit");

async function main() {
  const rdkit = await initRDKit();
  const properties = [];
  const keys = new Set();
  for (const block of JSON.parse(fs.readFileSync(0, "utf8"))) {
    const mol = rdkit.get_mol(block);
    const title = block.split("\n", 1)[0];
    if (!mol || !mol.is_valid() || mol.has_coords() !== 3 || mol.get_smiles().includes(".")) {
      throw new Error(`Expected a single sanitized 3D molecule for ${title}`);
    }
    const key = rdkit.get_inchikey_for_inchi(mol.get_inchi());
    const {amw} = JSON.parse(mol.get_descriptors());
    if (!key || keys.has(key) || !(amw > 0)) {
      throw new Error(`Check structure identity or mass for ${title}`);
    }
    keys.add(key);
    properties.push({inchikey: key, mw: amw.toFixed(3)});
    mol.delete();
  }
  process.stdout.write(JSON.stringify(properties));
}

main().catch(error => {
  console.error(error);
  process.exitCode = 1;
});
