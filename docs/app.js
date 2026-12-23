'use strict'
const $ = id => document.getElementById(id)
const demo = 'M207+ M173+ M343+ M269+ L23+ L51+ L52+ L11+ L151+ P312+ DF27+ U106- U152- L21- Z195?'
const states = ['Positive','Negative','Uncertain']
const symbols = ['+', '−', '?']
const state = s => s.weight > 0 ? 0 : s.weight < 0 ? 1 : 2
const number = n => n.toLocaleString('en-US')
function el(tag, cls, text) {
  const x = document.createElement(tag)
  x.className = cls
  if (text !== undefined) x.textContent = text
  return x
}
function button(label, cls, action) {
  const b = el('button', cls, label)
  b.onclick = action
  return b
}
function grove() {
  const graphic = $('grove')
  function draw(tag, attrs) {
    const node = document.createElementNS('http://www.w3.org/2000/svg', tag)
    for (const [k,v] of Object.entries(attrs)) node.setAttribute(k,v)
    graphic.append(node)
  }
  let seed = 28
  const rand = () => (seed = seed * 16807 % 2147483647)/2147483647
  const line = (x,y,x2,y2,lit) => {
    const mid = x+(x2-x)*.38
    draw('path',{d:'M'+x+' '+y+' H'+mid+' L'+(mid+Math.abs(y-y2))+' '+y2+' H'+x2,stroke:lit?'#cff899':'#78b0a3','stroke-width':lit?2:1,fill:'none',opacity:lit?1:.52})
    draw('circle',{cx:x2,cy:y2,r:lit?3.6:1.75,fill:lit?'#cff899':'#7fb0a3'})
  }
  function fork(x,y,step,depth,lit) {
    if (!depth) return
    for (const d of [-1,1]) {
      const x2 = x+76+rand()*19, y2 = y+d*step
      const next = lit && d === (depth%2 ? -1 : 1)
      line(x,y,x2,y2,next)
      fork(x2,y2,step*.53,depth-1,next)
    }
  }
  line(0,104,72,104,true)
  fork(72,104,51,5,true)
}
grove()
let names, parent, children, byNode, result, focusNode, filter, expanded, more, pendingDemo
let worker
function notify(text) {
  $('status').textContent = text
  $('status').hidden = !text
}
function busy(value) {
  for (const id of ['run','drop','example','reference','build','erase']) $(id).disabled = value
}
function clear(keepText=false) {
  result = null
  $('filters').replaceChildren()
  $('pathTitle').textContent = 'SNP path'
  byNode = new Map()
  $('path').replaceChildren()
  $('tree').replaceChildren()
  $('matches').replaceChildren()
  $('query').value = $('file').value = ''
  if (!keepText) $('markers').value = ''
  $('meta').textContent = $('tip').textContent = $('source').textContent = $('note').textContent = ''
  $('meta').hidden = document.querySelector('.hero').hidden = document.querySelector('.workspace').hidden = true
  notify('')
}
function analyze(payload, example=false) {
  clear(!payload.file)
  $('markers').readOnly = true
  pendingDemo = example
  busy(true)
  notify('Reading markers on this device…')
  worker.postMessage({...payload,build:+$('build').value})
}
function start(showExample=true) {
  if (worker) worker.terminate()
  clear(true)
  busy(true)
  notify('Opening the Y tree…')
  worker = new Worker('worker.js?v=8704')
  worker.postMessage({init:true,reference:$('reference').value})
  worker.onerror = () => {
    $('markers').readOnly = false
    $('reference').disabled = false
    notify('The reader could not start. Try the other tree or reload the page.')
  }
  worker.onmessage = ({data:r}) => {
    if (r.type === 'matches') return matches(r)
    $('markers').readOnly = false
    busy(false)
    if (r.type === 'error') return notify(r.reason)
    if (r.type === 'ready') {
      names = r.names
      parent = r.parent
      children = names.map(()=>[])
      for (let i=1;i<names.length;i++) children[parent[i]].push(i)
      const title = $('reference').value === 'ftdna' ? 'FTDNA · 8704 · 18 Dec 2026' : 'YFull YTree '+r.version+' · Yleaf coordinates'
      $('credit').textContent = title+' · '+number(names.length)+' nodes'
      if (showExample && (!$('markers').value.trim() || $('markers').value.trim() === demo)) analyze({text:demo},true)
      else notify('Tree loaded. Open a file or press Predict to use this tree.')
      return
    }
    notify('')
    result = r
    for (const s of r.sites) {
      if (!byNode.has(s.node)) byNode.set(s.node,[])
      byNode.get(s.node).push(s)
    }
    $('source').textContent = (pendingDemo ? 'Synthetic example' : r.mode)+'  ·  '+number(r.sites.length)+' matched SNPs'
    $('tip').textContent = names[r.tip] || 'Unresolved'
    $('note').textContent = r.tip === null ? 'No branch has enough support.' :
      r.stable === r.tip ? 'This call holds when any one scored SNP is removed.' :
      r.stable === null ? 'This call depends on individual markers.' :
      'Stable through '+names[r.stable]+' when any one scored SNP is removed.'
    const details = []
    if (r.skipped) details.push(number(r.skipped)+' unmatched Y records or tokens')
    if (r.calibration && Number.isFinite(r.calibration.floor) && Number.isInteger(r.calibration.controls)) {
      const c = r.calibration
      details.push(c.controls ? number(c.controls)+' controls · residual rate '+(100*c.floor).toFixed(3)+'%' : 'No calibration controls')
      if (r.percent === 20) details.push('20% of families · held-out evidence '+r.holdout)
    }
    $('meta').textContent = details.join(' · ')
    $('meta').hidden = !details.length
    document.querySelector('.hero').hidden = document.querySelector('.workspace').hidden = false
    select(r.tip ?? 0)
    if (!pendingDemo && matchMedia('(max-width:720px)').matches) {
      document.querySelector('.hero').scrollIntoView({block:'start'})
    }
  }
}
function lineage(i) {
  const path = [i]
  while (i) {i=parent[i]; path.push(i)}
  return path.reverse()
}
function select(i) {
  focusNode = i
  expanded = false
  more = false
  filter = -1
  $('query').value = ''
  $('matches').hidden = true
  tree()
  path()
  if (matchMedia('(max-width:610px)').matches && $('pathTitle').getBoundingClientRect().top < 0) $('pathTitle').scrollIntoView()
}
function branch(i,cls) {
  const b = button(names[i], 'branch '+cls, ()=>select(i))
  if (i===focusNode) b.setAttribute('aria-current','true')
  const s = byNode.get(i)
  if (s) b.append(el('span','marks',number(s.length)+' SNP'+(s.length===1?'':'s')))
  if (i===result.tip) b.append(el('span','flag','Call'))
  else if (i===result.stable) b.append(el('span','flag','Stable'))
  else if (children[i].length) b.append(el('span','arrow','›'))
  return b
}
function tree() {
  const host = $('tree')
  host.replaceChildren()
  const chain = lineage(focusNode)
  if (chain.length>7) host.append(button(expanded?'↑ Collapse ancestors':'↑ Show '+(chain.length-6)+' earlier branches','subtle',()=>{expanded=!expanded;tree()}))
  for (const i of expanded?chain:chain.slice(-6)) host.append(branch(i,'ancestor'))
  const kids = children[focusNode].slice().sort((a,b)=>Number(byNode.has(b))-Number(byNode.has(a)))
  const section = el('div','children')
  if (kids.length) {
    for (const k of more?kids:kids.slice(0,4)) section.append(branch(k,'child'))
    host.append(section)
    if (kids.length>4) host.append(button(more?'Show less':'Show all '+kids.length+' child branches','subtle',()=>{more=!more;tree()}))
  } else host.append(el('p','muted','This is a tip of the reference tree.'))
  $('home').hidden = focusNode === (result.tip ?? 0)
  host.scrollTop = 0
}
function path() {
  $('pathTitle').textContent = focusNode === result.tip ? 'SNP path' : 'Path to '+names[focusNode]
  const labels = $('filters')
  labels.replaceChildren()
  const counts = [0,0,0]
  for (const s of result.sites) counts[state(s)]++
  for (let i=0;i<3;i++) {
    const b = button('', 'toggle s'+i,()=>{filter = filter===i ? -1 : i;path()})
    b.append(el('b','',symbols[i]),el('span','',states[i]+' '+number(counts[i])))
    b.setAttribute('aria-pressed',filter===i)
    labels.append(b)
  }
  const host = $('path')
  host.replaceChildren()
  host.scrollTop = 0
  const chain = new Set(lineage(focusNode))
  const list = [...chain].filter(i=>byNode.has(i))
  const side = [...byNode.keys()].filter(i=>!chain.has(i))
  function group(items, title) {
    const filtered = items.filter(i=>byNode.get(i).some(s=>filter<0 || state(s)===filter))
    if (!filtered.length) return
    host.append(el('h3','group',title))
    const part=el('div','route')
    host.append(part)
    let offset = 0
    function draw() {
      for (const i of filtered.slice(offset,offset+50)) {
        const row=el('div','row'+(i===result.tip?' call':''))
        row.append(button(names[i],'node',()=>select(i)))
        const chips=el('div','chips')
        const sites=byNode.get(i).filter(s=>filter<0 || state(s)===filter)
        let at=0
        function markers() {
          for (const s of sites.slice(at,at+12)) {
            const chip=el('span','chip s'+state(s),s.marker)
            chip.append(el('b','',symbols[state(s)]))
            chip.title=states[state(s)]+(s.key==='0'?'':' · Y '+s.key.slice(0,-2)+' · '+s.key.at(-2)+' → '+s.key.at(-1))
            chips.append(chip)
          }
          at+=12
          if (at<sites.length) chips.append(button('+'+(sites.length-at)+' more','link',e=>{e.currentTarget.remove();markers()}))
        }
        markers()
        row.append(chips)
        part.append(row)
      }
      offset+=50
      if (offset<filtered.length) part.append(button('Show more branches','link',e=>{e.currentTarget.remove();draw()}))
    }
    draw()
  }
  group(list,'On this path')
  group(side,'Other tested branches')
  if (!host.childElementCount) host.append(el('p','muted','No markers in this group.'))
}
function matches({query,found}) {
  if ($('query').value.trim()!==query) return
  const list=$('matches')
  list.replaceChildren()
  for (const i of found) list.append(button(names[i],'',()=>select(i)))
  if (!found.length) list.append(el('p','muted','No matching branch or SNP.'))
  list.hidden=false
}
$('query').oninput = () => {
  const search=$('query').value.trim()
  $('matches').hidden = true
  if (search) worker.postMessage({search})
}
$('query').onkeydown = e => {
  if (e.key==='Escape') $('matches').hidden=true
  if (e.key==='Enter' && !$('matches').hidden) $('matches').querySelector('button')?.click()
}
document.addEventListener('click',e=>{if (!e.target.closest('.search')) $('matches').hidden=true})
$('jump').onclick = () => $('treeTitle').scrollIntoView({block:'start'})
$('home').onclick = ()=>select(result.tip ?? 0)
$('export').onclick = () => {
  const lines=['branch\tsnp\tstate\tscore']
  for (const s of result.sites) lines.push([names[s.node],s.marker,states[state(s)],s.weight.toFixed(5)].join('\t'))
  const a=el('a','')
  a.href=URL.createObjectURL(new Blob([lines.join('\n')],{type:'text/tab-separated-values'}))
  a.download='claderunner-snps.tsv'
  a.click()
  setTimeout(()=>URL.revokeObjectURL(a.href),1000)
}
$('about').onclick = () => $('modal').showModal()
document.querySelector('.close').onclick = () => $('modal').close()
$('reset').onclick = () => {
  clear()
  $('predictor').scrollIntoView()
  drop.focus({preventScroll:true})
}
$('erase').onclick = () => {
  clear()
  $('markers').focus()
}
$('example').onclick = () => {
  $('markers').value = demo
  analyze({text:demo},true)
}
const drop = $('drop')
drop.onclick = () => $('file').click()
function readFiles(files) {
  if (drop.disabled || !files.length) return
  if (files.length > 1) {
    notify('Choose one file at a time.')
    return
  }
  analyze({file:files[0]})
}
$('file').onchange = () => readFiles($('file').files)
for (const type of ['dragover','drop']) {
  window.addEventListener(type, e => {
    if (!e.dataTransfer.types.includes('Files')) return
    e.preventDefault()
    if (type === 'drop') drop.classList.remove('over')
  })
}
drop.ondragover = e => {
  if (!drop.disabled && e.dataTransfer.types.includes('Files')) {
    e.preventDefault()
    e.dataTransfer.dropEffect = 'copy'
    drop.classList.add('over')
  }
}
drop.ondragleave = () => drop.classList.remove('over')
drop.ondrop = e => {
  e.preventDefault()
  readFiles(e.dataTransfer.files)
}
$('markers').oninput = () => {
  if (result) clear(true)
  else if (!$('run').disabled) notify('')
}
$('build').onchange = () => {
  if (result && (result.mode.startsWith('VCF') || result.mode.startsWith('Genotypes'))) {
    clear(true)
    notify('Build changed. Open the file again to use this build.')
  }
}
$('markers').onkeydown = e => {
  if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') {
    e.preventDefault()
    $('run').click()
  }
}
$('run').onclick = () => {
  const text = $('markers').value.trim()
  if (!text) {
    notify('Paste SNPs first, or try the example.')
    $('markers').focus()
    return
  }
  analyze({text},text === demo)
}
$('reference').onchange = () => start(Boolean(result && pendingDemo))
start()
