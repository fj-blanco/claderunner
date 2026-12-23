import { readFile } from 'node:fs/promises'
import { readFileSync } from 'node:fs'
import assert from 'node:assert/strict'

let answer, tree, names
globalThis.self=globalThis
globalThis.postMessage = value => {answer=value}
self.moduleBytes=await readFile('docs/claderunner.wasm')
await import('../docs/worker.js')
const tests = JSON.parse(readFileSync(0,'utf8'))
for (const test of tests) {
  if (tree!==test.reference) {
    tree=test.reference
    await self.onmessage({data:{init:true,reference:tree}})
    names=answer.names
  }
  const file=new File([JSON.stringify(test)],'synthetic.json')
  await self.onmessage({data:{file,build:0}})
  assert.equal(answer.type,'result')
  for (const key of ['tip','stable']) assert.equal(names[answer[key]]??null,test[key])
}
console.log(tests.length+' simulated placements agree in Rust and Python.')
