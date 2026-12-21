#!/bin/sh
set -eu
cd "$(dirname "$0")"
compiler=${LEAN:-${LEAN_OVERRIDE:-lean}}
"$compiler" --version | grep -F 'version 4.36.0,' >/dev/null
report=$(mktemp)
trap 'rm -f "$report"' EXIT
"$compiler" -DwarningAsError=true A15Checks.lean > "$report" || { cat "$report"; exit 1; }
cat "$report"
diff -u AXIOMS.txt "$report"
node certify-a15.mjs > "$report" || { cat "$report"; exit 1; }
node --input-type=module - "$report" <<'JS'
import {readFileSync} from 'node:fs';
const parse = file => readFileSync(file,'utf8').trim().split('\n').map(line => JSON.parse(line));
const run=parse(process.argv[2]), reference=parse('certificate.ndjson');
for (const log of [run, reference]){
 const last=log.at(-1);
 if(!last.passed || last.result.computed!==34545 || last.result.countCoarse!==3056 ||
    last.result.countFine!==3664 || last.result.fineBoxes!==29312)
    throw Error('Unexpected replay summary');
}
console.log(JSON.stringify(run.at(-1)));
if(JSON.stringify(run)!==JSON.stringify(reference))
 console.error('Numerical diagnostics differ from reference. Review the full replay.');
JS
