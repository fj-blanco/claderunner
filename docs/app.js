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
// The diagram is a local view of the reference. Keep actual forks even when
// the stretch between two tested nodes has no observations.
function neighbourhood(center, columns) {
  const chain = lineage(center)
  const spine = new Set(chain)
  const nearby = new Map()
  for (const [node,sites] of byNode) {
    if (spine.has(node)) continue
    let child = node, steps = 1
    while (!spine.has(parent[child])) {
      child = parent[child]
      steps++
    }
    const fork = parent[child]
    const score = steps + chain.length - 1 - chain.indexOf(fork)
    const previous = nearby.get(child)
    if (!previous || score < previous.score ||
        (score === previous.score && sites.length > previous.count)) {
      nearby.set(child,{fork,node,score,count:sites.length})
    }
  }
  const options = [...nearby.values()].sort((a,b)=>a.score-b.score || b.count-a.count || a.node-b.node)
  const main = new Set([center])
  // Keep the stable ancestor visible even when the path spans many forks.
  if (spine.has(result.stable)) main.add(result.stable)
  const tested = chain.filter(i=>i !== center && byNode.has(i)).reverse()
  if (tested.length) main.add(tested[0])
  else if (center) main.add(parent[center])
  const neighbours = []
  const budget = columns - (options.some(x=>x.fork===center) ? 1 : 0)
  for (const option of options) {
    if (neighbours.length === 3) break
    if (!main.has(option.fork) && main.size >= budget) continue
    main.add(option.fork)
    neighbours.push(option)
  }
  for (const i of tested) {
    if (main.size >= budget) break
    main.add(i)
  }
  const path = chain.filter(i=>main.has(i))
  const nodes = new Map()
  for (const i of [...path,...neighbours.map(o=>o.node)]) nodes.set(i,{i,kids:[]})
  for (let j=1;j<path.length;j++) nodes.get(path[j-1]).kids.push(nodes.get(path[j]))
  for (const {fork,node} of neighbours) nodes.get(fork).kids.push(nodes.get(node))
  return nodes.get(path[0])
}

let chartCenter, chartColumns, chartNodes = new Map()
function plot(center) {
  const host = $('diagram')
  const width = host.clientWidth
  if (!width || !result) return
  const columns = Math.max(3,Math.min(5,Math.floor(width/126)))
  if (center === chartCenter && columns === chartColumns) return
  chartCenter = center
  chartColumns = columns
  chartNodes.clear()
  const root = neighbourhood(center,columns)
  const onCall = new Set(result.tip === null ? [] : lineage(result.tip))
  const visible = []
  let row=0, depth=0
  function place(node,level) {
    depth = Math.max(depth,level)
    node.level = level
    visible.push(node)
    if (!node.kids.length) node.y = row++
    else {
      node.kids.forEach(child=>place(child,level+1))
      node.y = (node.kids[0].y+node.kids.at(-1).y)/2
    }
  }
  place(root,0)
  const svg = document.createElementNS('http://www.w3.org/2000/svg','svg')
  svg.setAttribute('viewBox','0 0 1000 200')
  svg.setAttribute('preserveAspectRatio','none')
  svg.setAttribute('aria-hidden','true')
  host.replaceChildren(svg)
  host.style.height = Math.max(102,row*69)+'px'
  const x = n => (n.level+.5)/(depth+1)
  const y = n => (n.y+.5)/row
  for (const node of visible) {
    const i = node.i
    for (const child of node.kids) {
      const link = document.createElementNS(svg.namespaceURI,'path')
      const a = 1000*x(node), b = 1000*x(child), mid = (a+b)/2
      const top = 200*y(node), bottom = 200*y(child)
      link.setAttribute('d','M'+a+' '+top+' C'+mid+' '+top+' '+mid+' '+bottom+' '+b+' '+bottom)
      if (onCall.has(child.i)) link.classList.add('trace')
      if (parent[child.i] !== i) link.classList.add('skipped')
      svg.append(link)
    }
    const b = button('', 'fork', ()=>select(i,true))
    b.dataset.node = i
    b.style.left = (100*x(node))+'%'
    b.style.top = (100*y(node))+'%'
    b.style.maxWidth = (86/(depth+1))+'%'
    b.classList.toggle('trace',onCall.has(i))
    b.classList.toggle('predicted',i===result.tip)
    const role = branchRole(i)
    if (role) b.append(el('span','role',role))
    b.append(el('span','branchName',names[i]))
    const sites = byNode.get(i) || []
    const counts = tally(sites)
    const line = el('span','tally')
    if (sites.length===1 && sites[0].marker.length<=9) {
      const k = state(sites[0])
      line.append(el('span','s'+k,sites[0].marker+symbols[k]))
    } else {
      counts.forEach((v,k)=>{if (v) line.append(el('span','s'+k,symbols[k]+number(v)))})
    }
    if (line.childElementCount) b.append(line)
    const summary = counts.map((v,k)=>v ? number(v)+' '+states[k].toLowerCase() : '').filter(Boolean)
    const label = [names[i],i===result.tip?'prediction':'',i===result.stable?'stable branch':'',
      ...summary,sites.length?'':'no tested SNPs'].filter(Boolean).join(', ')
    b.title = label
    b.setAttribute('aria-label',label)
    host.append(b)
    chartNodes.set(i,b)
  }
}

function branchRole(i) {
  if (i===result.tip) return i===result.stable ? 'Stable call' : 'Prediction'
  return i===result.stable ? 'Stable' : ''
}

function tally(sites) {
  const counts = [0,0,0]
  for (const s of sites) counts[state(s)]++
  return counts
}

function inspectBranch() {
  const i = focusNode
  for (const [node,b] of chartNodes) b.setAttribute('aria-pressed',String(node===i))
  const home = i === (result.tip ?? 0)
  $('toCall').hidden = home
  $('diagramHint').hidden = !home
  $('inspected').textContent = names[i]
  $('direct').replaceChildren()
  const sites = byNode.get(i) || []
  const bar = $('breakdown')
  bar.replaceChildren()
  bar.hidden = sites.length < 2
  if (!bar.hidden) {
    tally(sites).forEach((count,k)=>{
      if (!count) return
      const part = el('span','s'+k,symbols[k]+number(count))
      part.title = number(count)+' '+states[k].toLowerCase()+' SNPs'
      part.setAttribute('aria-label',part.title)
      bar.append(part)
    })
  }
  if (!sites.length) $('direct').textContent = 'No SNPs tested on this branch'
  let offset = 0
  function next() {
    for (const s of sites.slice(offset,offset+5)) $('direct').append(markerChip(s))
    offset += 5
    if (offset<sites.length) $('direct').append(button('+'+number(sites.length-offset)+' more','link',e=>{
      e.currentTarget.remove()
      next()
    }))
  }
  next()
}

new ResizeObserver(()=>{
  if (result && chartCenter !== undefined) {
    const before = chartColumns
    plot(chartCenter)
    if (!chartNodes.has(focusNode)) plot(focusNode)
    if (chartColumns !== before) inspectBranch()
  }
}).observe($('diagram'))

function showMarker(s) {
  const k = state(s)
  $('markerName').textContent = s.marker
  $('markerState').textContent = [
    'Positive (+) · Supports the derived allele.',
    'Negative (−) · Supports the ancestral allele.',
    'Uncertain (?) · This SNP had no weight in the prediction.'
  ][k]
  $('markerState').className = 's'+k
  const facts = $('markerFacts')
  facts.replaceChildren()
  function fact(label,value) {
    facts.append(el('dt','',label),el('dd','',value))
  }
  fact('Branch',names[s.node])
  fact('Tree',$('reference').selectedOptions[0].textContent)
  if (s.key === '0') fact('Position','Unavailable for this build')
  else {
    fact('Position',result.build+' · Y '+number(Number(s.key.slice(0,-2))))
    fact('Ancestral → derived',s.key.at(-2)+' → '+s.key.at(-1))
    if (s.source) fact('Coordinates',s.source)
  }
  $('marker').showModal()
}

function markerChip(s) {
  const chip=button(s.marker,'chip s'+state(s),()=>showMarker(s))
  chip.setAttribute('aria-haspopup','dialog')
  chip.setAttribute('aria-label',s.marker+', '+states[state(s)].toLowerCase()+', show marker details')
  chip.append(el('b','',symbols[state(s)]))
  chip.title=states[state(s)]+(s.key==='0'?'':' · Y '+s.key.slice(0,-2)+' · '+s.key.at(-2)+' → '+s.key.at(-1))
  if (s.source) chip.title+=' · '+s.source
  return chip
}

let names, parent, children, byNode, result, focusNode, filter, expanded, more, pendingDemo
let worker
function notify(text) {
  $('status').textContent = text
  $('status').hidden = !text
}
function busy(value) {
  for (const id of ['run','drop','example','reference','build','erase']) $(id).disabled = value
}
function showFile(state='', file) {
  const reading = state === 'reading'
  const failed = state === 'error'
  if (state) drop.dataset.state = state
  else delete drop.dataset.state
  $('choose').hidden = $('fileHint').hidden = Boolean(state)
  $('receipt').hidden = !state
  $('fileActions').hidden = !state || reading
  $('fileHeading').textContent = state ? 'Selected file' : 'Open a file'
  if (file || !state) $('filename').textContent = $('filename').title = file?.name || ''
  $('fileState').textContent = !state ? '' : reading ? 'Reading file…' : failed ? 'Couldn’t read file' : 'File loaded'
  $('fileIcon').setAttribute('d', reading ? 'M12 6v6l4 2' : failed ? 'M8 8l8 8m0-8-8 8' : 'M7 12l3 3 7-7')
  $('fileFacts').textContent = !state ? '' : reading ? 'Processing on this device' :
    failed ? 'Check the file and genome build' : $('source').textContent
  drop.title = state ? 'Replace file' : ''
}
function clear(keepText=false) {
  showFile()
  chartCenter = undefined
  chartNodes.clear()
  $('stable').hidden = true
  $('marker').close()
  for (const id of ['diagram','direct','inspected','breakdown','stableName','markerName','markerState','markerFacts']) $(id).replaceChildren()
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
  if (payload.file) showFile('reading',payload.file)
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
  worker = new Worker('worker.js?v=6')
  worker.postMessage({init:true,reference:$('reference').value})
  worker.onerror = () => {
    $('markers').readOnly = false
    $('reference').disabled = false
    if (!$('receipt').hidden) showFile('error')
    notify('The reader could not start. Try the other tree or reload the page.')
  }
  worker.onmessage = ({data:r}) => {
    if (r.type === 'matches') return matches(r)
    $('markers').readOnly = false
    busy(false)
    if (r.type === 'error') {
      if (!$('receipt').hidden) showFile('error')
      return notify(r.reason)
    }
    if (r.type === 'ready') {
      names = r.names
      parent = r.parent
      children = names.map(()=>[])
      for (let i=1;i<names.length;i++) children[parent[i]].push(i)
      const title = $('reference').value === 'ftdna' ? 'FTDNA · 8704 · 18 Dec 2026' : 'YFull YTree '+r.version+' · Yleaf and FTDNA coordinates'
      $('credit').textContent = title+' · '+number(names.length)+' nodes'
      if (showExample && (!$('markers').value.trim() || $('markers').value.trim() === demo)) analyze({text:demo},true)
      else notify('Tree loaded. Open a file or press Predict to use this tree.')
      return
    }
    notify('')
    result = r
    // Capture the active build. BAM reports always use GRCh37.
    result.build = r.mode.startsWith('BAM') || !$('build').selectedIndex ? 'GRCh37' : 'GRCh38'
    for (const s of r.sites) {
      if (!byNode.has(s.node)) byNode.set(s.node,[])
      byNode.get(s.node).push(s)
    }
    $('source').textContent = (pendingDemo ? 'Synthetic example' : r.mode)+'  ·  '+number(r.sites.length)+' matched SNPs'
    if (!$('receipt').hidden) showFile('loaded')
    $('tip').textContent = names[r.tip] || 'Unresolved'
    const distinct = r.stable !== null && r.stable !== r.tip
    $('stable').hidden = !distinct
    $('stableName').textContent = distinct ? names[r.stable] : ''
    $('note').textContent = r.tip === null ? (r.sites.some(s=>s.weight>0) ? 'No branch passed both checks. Include upstream SNPs if you have them.' : 'No branch has positive support.') :
      r.stable === r.tip ? 'This branch keeps its support when any one SNP score is set to zero.' :
      r.stable === null ? 'No branch stays supported across all single-SNP checks.' :
      'This ancestor keeps its support when any one SNP score is set to zero.'
    const details = []
    if (r.mode !== 'Signed SNPs') {
      const other = $('reference').value === 'yfull' ? 'FTDNA' : 'Yleaf'
      const added = r.sites.reduce((n,s)=>n+Number(s.source===other),0)
      if (added) details.push(number(added)+' SNPs matched using '+other+' coordinates')
    }
    if (r.skipped) details.push(number(r.skipped)+' unmatched Y records or tokens')
    if (r.calibration && Number.isFinite(r.calibration.floor) && Number.isInteger(r.calibration.controls)) {
      const c = r.calibration
      details.push(c.controls ? number(c.controls)+' controls · residual rate '+(100*c.floor).toFixed(3)+'%' : 'No calibration controls')
      if (r.percent === 20) details.push('20% of families · '+(r.holdout ? 'held-out evidence '+r.holdout : 'no reserve check for this prediction'))
    }
    $('meta').textContent = details.join(' · ')
    $('meta').hidden = !details.length
    document.querySelector('.hero').hidden = document.querySelector('.workspace').hidden = false
    select(r.tip ?? 0)
    if (!pendingDemo && matchMedia('(max-width:720px)').matches) {
      const target = $('receipt').hidden ? document.querySelector('.hero') : drop
      target.scrollIntoView({block:'start'})
    }
  }
}
function lineage(i) {
  const path = [i]
  while (i) {i=parent[i]; path.push(i)}
  return path.reverse()
}
function select(i,fromMap=false) {
  focusNode = i
  expanded = false
  more = false
  filter = -1
  $('query').value = ''
  $('matches').hidden = true
  tree()
  path()
  if (!chartNodes.has(i) || i === (result.tip ?? 0)) plot(i)
  inspectBranch()
  if (!fromMap && matchMedia('(max-width:610px)').matches && $('pathTitle').getBoundingClientRect().top < 0) $('pathTitle').scrollIntoView()
}
function branch(i,cls) {
  const b = button(names[i], 'branch '+cls, ()=>select(i))
  if (i===focusNode) b.setAttribute('aria-current','true')
  const s = byNode.get(i)
  if (s) b.append(el('span','marks',number(s.length)+' SNP'+(s.length===1?'':'s')))
  if (branchRole(i)) b.append(el('span','flag',branchRole(i)))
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
  const counts = tally(result.sites)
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
        const label = button(names[i],'node',()=>select(i))
        if (branchRole(i)) label.append(el('span','role',branchRole(i)))
        row.append(label)
        const chips=el('div','chips')
        const sites=byNode.get(i).filter(s=>filter<0 || state(s)===filter)
        let at=0
        function markers() {
          for (const s of sites.slice(at,at+12)) {
            chips.append(markerChip(s))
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
  group(list.reverse(),'From this branch to the root')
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
$('stable').onclick = ()=>{
  select(result.stable,true)
  chartNodes.get(result.stable)?.focus({preventScroll:true})
  $('diagram').scrollIntoView({block:'nearest'})
}
$('toCall').onclick = ()=>select(result.tip ?? 0,true)
$('goPath').onclick = ()=>{
  $('pathTitle').focus({preventScroll:true})
  $('pathTitle').scrollIntoView({block:'start'})
}
$('home').onclick = ()=>select(result.tip ?? 0)
$('export').onclick = () => {
  const lines=['branch\tsnp\tstate\tscore\tcoordinate_source']
  for (const s of result.sites) lines.push([names[s.node],s.marker,states[state(s)],s.weight.toFixed(5),s.source].join('\t'))
  const a=el('a','')
  a.href=URL.createObjectURL(new Blob([lines.join('\n')],{type:'text/tab-separated-values'}))
  a.download='claderunner-snps.tsv'
  a.click()
  setTimeout(()=>URL.revokeObjectURL(a.href),1000)
}
$('about').onclick = () => $('modal').showModal()
for (const dialog of document.querySelectorAll('dialog'))
  dialog.querySelector('.close').onclick = () => dialog.close()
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
drop.onclick = $('replace').onclick = () => $('file').click()
$('remove').onclick = ()=>{
  clear()
  drop.focus()
}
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
  if (result || !$('receipt').hidden) clear(true)
  else if (!$('run').disabled) notify('')
}
$('build').onchange = () => {
  if (drop.dataset.state === 'error' || /^(VCF|Genotypes)/.test(result?.mode)) {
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
