import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { createHash } from 'node:crypto';
const [checkout, snapshot, local, payload] = process.argv.slice(2);
const source = async file => import(pathToFileURL(resolve(checkout,file)));
const {judge,admitted,boardTopK} = await source('src/gate.ts');
const {curveFamilies} = await source('src/family.ts');
const raw=readFileSync(snapshot);
const value=JSON.parse(raw);
const items = Object.values(value).find(x=>Array.isArray(x));
const cert=JSON.parse(readFileSync(local));
const {ainvs}=JSON.parse(readFileSync(payload));
function invariant(x) {
  const [a,b,c,d,e]=x.map(BigInt);
  const v=a*a+4n*b,w=a*c+2n*d,z=c*c+4n*e,t=a*a*e+4n*b*e-a*c*d+b*c*c-d*d;
  return [v*v-24n*w, -(v**3n)+36n*v*w-216n*z,9n*v*w*z-v*v*t-8n*w**3n-27n*z*z];
}
const [c4,c6,delta]=invariant(ainvs);
const sameJ=items.filter(record=>{const [c,,d]=invariant(record.ainvs);return c**3n*delta===c4**3n*d;}).length;
const candidate={naive_height:Number(cert.naiveLogHeight),faltings_height:Number(cert.faltingsHeight),
  conductor:cert.conductor,discriminant:cert.discriminant,torsion:cert.torsion,families:curveFamilies(String(c4),String(c6))};
const rivals=items.filter(x=>Number(x.rank_lower_bound)>=25).map(o=>({...o,torsion:JSON.stringify(o.torsion),
  naive_height:Number(o.naive_height),faltings_height:o.faltings_height==null?null:Number(o.faltings_height)}));
const judgement=judge(candidate,rivals);
console.log(JSON.stringify({snapshotSha256:createHash('sha256').update(raw).digest('hex'),entries:items.length,highestLowerBound:Math.max(...items.map(o=>Number(o.rank_lower_bound))),sameJ,rivals:rivals.length,
 boardLimit:boardTopK(25),localAdmissionTest:admitted(judgement,boardTopK(25)),judgement,submissionMade:false},null,2));
