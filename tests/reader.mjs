// Run from the repository root with Node 22 or newer.
import assert from 'node:assert/strict'
import { readFile } from 'node:fs/promises'
import { gzipSync } from 'node:zlib'

let answer
globalThis.self = globalThis
globalThis.postMessage = value => { answer = value }
self.moduleBytes = await readFile('docs/claderunner.wasm')
await import('../docs/worker.js')
async function ask(data) {
  answer = undefined
  await self.onmessage({data})
  assert.ok(answer)
  return answer
}
const {names} = await ask({init:true, reference:'yfull'})
assert.equal(names.length, 44271)
let response = await ask({text:'M269+ S116+ P312+ DF27- DF27+ L21?', build:0})
assert.equal(response.tip, null)
assert.ok(response.sites.some(s => s.weight > 0 && names[s.node] === 'R-P312'))
assert.equal(response.sites.length,4)
assert.equal(response.sites.filter(x => !x.weight).length,2)
assert.equal((await ask({text:'P312-', build:0})).tip,null)

const header = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n'
const body = 'Y\t22157311\t.\tA\tC\t.\tPASS\t.\tGT:AD:GQ\t0:9,0:40\n'
async function vcf(text,build=0) {
  return ask({file:new File([gzipSync(text)], 'example.vcf.gz'), build})
}
response = await vcf(header+body)
assert.equal(response.tip, null)
assert.ok(response.sites.some(s => s.weight > 0 && names[s.node] === 'R-P312'))
assert.equal((await vcf(header+body+body)).tip,null)
assert.equal((await vcf(header+body.replace('9,0','5,4'))).tip,null)
assert.equal((await vcf(header+body.replace(':40',':2'))).tip,null)
assert.equal((await vcf(header+body.replace('0:9','0/1:9'))).tip,null)
assert.equal((await vcf(header.trimEnd()+'\tSECOND\n'+body)).type,'error')
assert.equal((await vcf('##contig=<ID=Y,length=59373566>\n'+header+body,1)).type,'error')
response = await vcf(header+body.replace('22157311','19995425'),1)
assert.equal(response.tip, null)
assert.ok(response.sites.some(s => s.weight > 0 && names[s.node] === 'R-P312'))

// The same physical SNP belongs to a YFull branch on both genome builds.
for (const [build, pos] of [[0, 5901943], [1, 6033902]]) {
  const row = 'Y\t'+pos+'\t.\tG\tA\t.\tPASS\t.\tGT:AD:GQ\t1:0,3:60\n'
  const call = await vcf(header+row,build)
  assert.equal(names[call.sites[0].node], 'R-YP4141')
  assert.ok(call.sites[0].weight > 0)
  assert.equal(call.sites[0].marker, 'FT258')
  assert.equal(call.sites[0].source, 'FTDNA')
  const second = row.replace(String(pos), build ? '3544879' : '3412920').replace('G\tA','T\tC')
  const sparse = await vcf(header+second+row,build)
  assert.equal(sparse.tip, null)
  assert.equal(sparse.sites.length, 2)
  assert.ok(sparse.sites.every(s => names[s.node] === 'R-YP4141' && s.weight > 0))
  assert.equal((await vcf(header+row+row,build)).sites[0].weight, 0)
}
assert.equal((await vcf(header+body)).sites[0].source,'Yleaf')

const ft = await ask({init:true,reference:'ftdna'})
assert.equal(ft.names.length,112881)
const sparseFT = await vcf(header+body)
assert.equal(ft.names[sparseFT.sites[0].node], 'R-P312')
assert.equal(sparseFT.tip, null)
const supported = await ask({text:'M207+ M173+ M343+ M269+ L23+ L51+ L52+ L11+ L151+ P312+ DF27+ U106- U152- L21- Z195?',build:0})
assert.equal(ft.names[supported.tip], 'R-DF27')
assert.equal(ft.names[supported.stable], 'R-L151')
for (const format of ['claderunner','claderunner-beta1','claderunner-beta2']) {
  const report = {format,reference:'ftdna-8704',sites:[[1,2]],percent:20,tip:'old',reserve:{status:'support'}}
  const saved = await ask({file:new File([JSON.stringify(report)],'report.json'),build:0})
  assert.equal(saved.type,'result')
  assert.equal(saved.holdout,null)
}
console.log('Reference, signed markers, VCF and build checks passed.')
const mismatch = {format:'claderunner-beta1', reference:'yfull', sites:[[1,2]]}
const error = await ask({file:new File([JSON.stringify(mismatch)],'report.json'),build:0})
assert.equal(error.type, 'error')
assert.match(error.reason, /different tree/)
