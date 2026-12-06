import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
const [checkout, input] = process.argv.slice(2);
const get = async name => import(pathToFileURL(resolve(checkout, name)));
const { verify } = await get('src/verify.ts');
const { loadGp } = await get('scripts/load-pari.mjs');
const result = verify(await loadGp(), JSON.parse(readFileSync(input, 'utf8')));
const c = result.independence?.certificate;
if (!result.ok || !result.allPointsOnCurve || !result.independence.independent ||
    result.independence.rankLowerBound !== 25 || c.matrixRank !== 25 ||
    c.torsionRank !== 0 || c.primes.length !== 28 || c.halvings !== 0) {
  throw Error('Local ICARM witness failed');
}
console.log(JSON.stringify({verifiedLocally:true,primeCount:c.primes.length,matrixRank:c.matrixRank,
  torsionRank:c.torsionRank,halvings:c.halvings,primes:c.primes,conductor:result.conductor,
  discriminant:result.curve.discriminant,naiveLogHeight:result.height.naiveLogHeight,
  faltingsHeight:result.faltingsHeight,torsion:result.torsion},null,2));
