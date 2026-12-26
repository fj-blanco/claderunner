// CladeRunner. The worker holds the reference and the current request only.
'use strict'
let names, parent, nodes, labels, alleles, aliases, coordinates, engine, reference, shared
const simple = Math.log(99)

async function unpack(module, key) {
  const sections = WebAssembly.Module.customSections(module,key)
  if (sections.length !== 1) throw Error('This reference is missing. Reload the page.')
  const stream = new Blob(sections).stream().pipeThrough(new DecompressionStream('deflate'))
  return new Response(stream).arrayBuffer()
}

async function load(key) {
  reference = key === 'yfull' ? 'yfull' : 'ftdna-8704'
  const bytes = self.moduleBytes || await (await fetch('claderunner.wasm?v=6')).arrayBuffer()
  const module = await WebAssembly.compile(bytes)
  engine = (await WebAssembly.instantiate(module)).exports
  const raw = await unpack(module,reference)
  const [n,k] = new Uint32Array(raw,0,2)
  shared = new Uint8Array(await unpack(module,reference+'-shared'))
  if (shared.length !== k) throw Error('This marker index is incomplete.')
  parent = new Uint32Array(raw,8,n)
  nodes = new Uint32Array(raw,8+4*n,k)
  alleles = [new Uint32Array(raw,8+4*(n+k),k), new Uint32Array(raw,8+4*(n+2*k),k)]
  const strings = new TextDecoder().decode(new Uint8Array(raw,8+4*(n+3*k))).split('\n')
  if (strings.length !== n+k) throw Error('Incomplete marker table.')
  names = strings.slice(0,n)
  labels = strings.slice(n)
  aliases = new Map()
  coordinates = [new Map(), new Map()]
  for (let id=0; id<k; id++) {
    for (const name of labels[id].split('/')) aliases.set(name,id)
    for (let b=0;b<2;b++) {
      const pos = alleles[b][id] >>> 4
      if (pos) coordinates[b].set(pos,id)
    }
  }
  postMessage({type:'ready',names,parent:parent.slice(),version:reference === 'yfull'?'14.08.0':'8704'})
}

function coordinate(id,build) {
  const x = alleles[build][id]
  return x ? String(x >>> 4)+'ACGT'[(x >>> 2)&3]+'ACGT'[x&3] : '0'
}

function place(observations) {
  const k = observations.length
  engine.resize(parent.length,k)
  const memory = engine.memory.buffer
  new Uint32Array(memory,engine.parents(),parent.length).set(parent)
  const sites = new Uint32Array(memory,engine.sites(),k)
  const weights = new Float64Array(memory,engine.weights(),k)
  for (let i=0;i<k;i++) {
    sites[i]=observations[i].node
    weights[i]=observations[i].weight
  }
  const code = engine.place()
  return {tip:Number(code & 0xffffffffn)||null, stable:Number(code >> 32n)||null}
}

function polarize(x) {
  const e = Math.exp(-Math.abs(x))
  return Math.sign(x) * Math.log((.999 + .001 * e) / (.001 + .999 * e))
}

function genotype(fields, derived) {
  const gt = (fields.GT || '').split(/[|/]/)
  if (gt.length > 2 || !gt.every(x => x === gt[0] && /^[01]$/.test(x))) return 0
  const sign = +gt[0] === derived ? 1 : -1
  let x = sign * simple
  for (const key of ['PL', 'GL', 'AD']) {
    if (!fields[key] || fields[key].split(',').includes('.')) continue
    const values = fields[key].split(',').map(Number)
    if (!values.every(Number.isFinite) || fields[key].split(',').includes('')) return 0
    if (key === 'AD') {
      const a = values[1-derived], d = values[derived]
      if (values.length !== 2 || !values.every(Number.isInteger) || Math.min(a,d) < 0 ||
          5*Math.min(a,d) > a+d || (d-a)*sign <= 0) return 0
      x = 0
      for (let i = 0; i < 4; i++) x += Math.log((d+4/98+i)/(a+4/98+i))
      x = Math.min(6, Math.max(-6, x))
    } else {
      if (values.length !== gt.length+1) return 0
      const factor = key === 'PL' ? -Math.LN10 / 10 : Math.LN10
      x = factor * (values[derived*gt.length] - values[(1-derived)*gt.length])
      if (x*sign <= 0) return 0
    }
    break
  }
  if (fields.GQ !== undefined && fields.GQ !== '.') {
    const q = Number(fields.GQ), err = 10 ** (-q/10)
    if (!Number.isFinite(q) || err >= .5) return 0
    x = sign * Math.min(Math.abs(x), Math.log1p(-err)+q*Math.LN10/10)
  }
  return Number.isFinite(x) ? x : 0
}

// A BGZF file is a series of independent gzip streams. Some browsers
// reject the second header if the whole file is sent to one decompressor.
function bgzf(stream) {
  let pending = new Uint8Array()
  return stream.pipeThrough(new TransformStream({
    async transform(part, controller) {
      let bytes = part
      if (pending.length) {
        bytes = new Uint8Array(pending.length+part.length)
        bytes.set(pending)
        bytes.set(part, pending.length)
      }
      let at = 0
      while (at+18 <= bytes.length) {
        const size = 1 + bytes[at+16] + 256*bytes[at+17]
        if (bytes[at+12] !== 66 || bytes[at+13] !== 67 || size < 28)
          throw Error('Invalid BGZF block.')
        if (at+size > bytes.length) break
        const block = new Blob([bytes.subarray(at,at+size)])
        const raw = block.stream().pipeThrough(new DecompressionStream('gzip'))
        controller.enqueue(new Uint8Array(await new Response(raw).arrayBuffer()))
        at += size
      }
      pending = bytes.slice(at)
    },
    flush() {
      if (pending.length) throw Error('The compressed file ends inside a BGZF block.')
    }
  }))
}

async function *lines(file) {
  const magic = new Uint8Array(await file.slice(0,18).arrayBuffer())
  let stream = file.stream()
  if (magic[0] === 31 && magic[1] === 139) {
    stream = magic[3] === 4 && magic[12] === 66 && magic[13] === 67
      ? bgzf(stream) : stream.pipeThrough(new DecompressionStream('gzip'))
  }
  const reader = stream.pipeThrough(new TextDecoderStream()).getReader()
  let buffer = ''
  while (true) {
    const part = await reader.read()
    if (part.done) break
    const chunk = (buffer+part.value).split('\n')
    buffer = chunk.pop()
    if (buffer.length > 4000000) throw Error('This line is too long. Use a single-sample file.')
    for (const line of chunk) yield line.trimEnd()
  }
  if (buffer) yield buffer.trimEnd()
}

async function analyze({text, file, build}) {
  const seen = new Map()
  let skipped = 0, mode = 'Signed SNPs', calibration, holdout, percent
  function record(id,x,label) {
    if (id === undefined) { skipped++; return }
    // A duplicated genomic position is masked. Identical signed aliases count once.
    if (seen.has(id)) {
      if (!label || seen.get(id).x !== x) seen.get(id).x = 0
      return
    }
    seen.set(id, {x,label})
  }
  function signed(line) {
    for (const word of line.toUpperCase().split(/[\s,;]+/).filter(Boolean)) {
      const token = word.replace(/−/g,'-')
      if (!/[+?-]$/.test(token)) { skipped++; continue }
      const marker = token.slice(0,-1)
      record(aliases.get(marker), ({'+':simple,'-':-simple,'?':0})[token.at(-1)], marker)
    }
  }
  if (!file) signed(text)
  else if (/\.json$/i.test(file.name)) {
    if (file.size > 20000000) throw Error('This report is too large.')
    const report = JSON.parse(await file.text())
    if (!['claderunner','claderunner-beta1','claderunner-beta2'].includes(report.format) || !Array.isArray(report.sites))
      throw Error('Choose a CladeRunner BAM report.')
    if (report.reference !== reference) throw Error('This report uses a different tree. Select the matching reference and reopen the report.')
    for (const [id,x] of report.sites) {
      if (!Number.isInteger(id) || id<0 || id>=nodes.length || !Number.isFinite(x) || seen.has(id))
        throw Error('Invalid marker in the report.')
      record(id,x)
    }
    mode = 'BAM · GRCh37'
    build = 0
    calibration = report.calibration
    percent = report.percent
    holdout = report.reserve && {tip:report.tip,status:report.reserve.status}
  } else {
    if (/\.(bam|cram|bai|zip|bed)$/i.test(file.name))
      throw Error('Run the BAM reader locally, then open its JSON report. ZIP and PLINK files are unsupported.')
    let vcf = false, header = false, kind
    for await (const line of lines(file)) {
      if (!line) continue
      if (line.startsWith('#')) {
        if (line.startsWith('##fileformat=VCF')) vcf = true
        if (/^##contig=<ID=(?:chrY|Y|24),/i.test(line)) {
          const length = line.match(/length=(\d+)/i)?.[1]
          if (length && +length !== [59373566,57227415][build])
            throw Error('The Y length does not match the selected genome build.')
        }
        if (line.startsWith('#CHROM')) {
          if (line.split('\t').length !== 10) throw Error('Choose a VCF with one sample.')
          vcf = header = true
        }
        continue
      }
      const cols = line.replace(/"/g,'').split(vcf ? '\t' : /[\s,]+/)
      if (!kind) {
        if (/^rsid$/i.test(cols[0])) continue
        kind = vcf ? 'VCF' : cols.length >= 4 && /^(?:chr)?(?:\d+|X|Y|MT)$/i.test(cols[1]) ? 'Genotypes' : 'Signed SNPs'
      }
      if (kind === 'Signed SNPs') { signed(line); continue }
      mode = kind + ' · GRCh' + (37+build)
      if (vcf && !header) throw Error('Missing VCF sample header.')
      if (!/^(?:chrY|Y|24)$/i.test(cols[vcf ? 0 : 1])) continue
      const id = coordinates[build].get(+cols[vcf ? 1 : 2])
      if (id === undefined) { skipped++; continue }
      const pair = coordinate(id,build).slice(-2)
      let x = 0
      if (vcf) {
        const [,,,ref,alt,,filter,,format,sample] = cols
        if (cols.length === 10 && ['PASS','.'].includes(filter) && ref !== alt &&
            (ref+alt === pair || alt+ref === pair)) {
          const values = sample.split(':')
          x = genotype(Object.fromEntries(format.split(':').map((k,i)=>[k,values[i]])), +(alt === pair[1]))
        }
      } else {
        const bases = cols.slice(3).join('').toUpperCase()
        if (/^([ACGT])\1?$/.test(bases))
          x = bases[0] === pair[0] ? -simple : bases[0] === pair[1] ? simple : 0
      }
      record(id,x)
    }
  }
  if (!seen.size) throw Error('No matching Y markers. Check the build or try signed SNPs such as M269+ P312+.')
  const primary = reference==='yfull' ? 'Yleaf' : 'FTDNA'
  const other = reference==='yfull' ? 'FTDNA' : 'Yleaf'
  const sites = Array.from(seen, ([id,{x,label}]) => {
    const node=nodes[id], markers=labels[id]
    const key=coordinate(id,build)
    const source=key==='0' ? '' : (shared[id] & (1<<build)) ? other : primary
    return {node, marker:label || markers.split('/')[0], weight:polarize(x), key, source}
  })
  sites.sort((a,b) => a.node-b.node)
  const prediction = place(sites)
  // Older reports may have tested a different branch in the reserved reads.
  const verified = holdout && prediction.tip && names[prediction.tip] === holdout.tip
  postMessage({type:'result', sites, skipped, mode, calibration, percent,
    holdout:verified ? holdout.status : null, ...prediction})
}

self.onmessage = async ({data}) => {
  try {
    if (data.init) await load(data.reference)
    else if (data.search !== undefined) {
      const q = data.search.toUpperCase()
      const exact = aliases.get(q)
      const found = exact === undefined ? [] : [nodes[exact]]
      const i = names.findIndex(n => n.toUpperCase() === q)
      if (i !== -1) found.unshift(i)
      for (let j = 0; j < names.length && found.length < 10; j++)
        if (names[j].toUpperCase().startsWith(q)) found.push(j)
      postMessage({type:'matches', query:data.search, found:[...new Set(found)]})
    } else await analyze(data)
  } catch (e) {
    const reason = e instanceof SyntaxError ? 'Invalid report.' : e instanceof TypeError ?
      'Could not read the file. Check its format and compression.' : e.message
    postMessage({type:'error', reason})
  }
}
