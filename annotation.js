// Annotation reading, shared by the main page and the reads view. Plain script: defines globals.
//   GenBank: reference -> FASTA + features (main page); GenBank feature files (reads view)
//   BED / BED12, GFF3, GTF: annotation tracks in the reads view (parseFeatures)
// Feature records: { start, end (0-based half-open), strand, type, name, info, blocks?, thick?, color?,
//   coding? (translated: CDS, or a transcript with CDS parts), phase? (bases before the first
//   codon, at the 5' end), table? (genetic code, NCBI transl_table) }

// GFF types describing the whole sequence, not a feature: left out of the tracks
const FEAT_SKIP_TYPES = new Set(['region', 'chromosome', 'contig', 'supercontig', 'scaffold', 'source', 'databank_entry']);

// FASTA sequence lines of 80 characters
const wrap80 = (seq) => seq.replace(/(.{80})/g, '$1\n').replace(/\n$/, '');

// GenBank location -> strand + 0-based half-open segments. Handles complement(), join()/order(),
// partial ends (<, >) and single bases; segments on other records (ACC.1:10..20) and
// between-base sites (10^11) are skipped.
function parseGenbankLocation(loc) {
    const strand = /complement\(/.test(loc) ? '-' : '+';
    const clean = loc.replace(/[A-Za-z][\w.]*:[<>]?\d+(?:\.\.[<>]?\d+)?/g, '').replace(/\d+\^\d+/g, '');
    const segs = [...clean.matchAll(/<?(\d+)(?:\.\.>?(\d+))?/g)].map(m => [parseInt(m[1], 10) - 1, parseInt(m[2] || m[1], 10)]);
    return { strand, segs };
}

// One GenBank feature -> feature records for the reads view's annotation track:
// { start, end, strand, type, name, info, blocks? } (blocks = joined segments, as exons)
function genbankFeature(type, loc, q, L) {
    const { strand, segs } = parseGenbankLocation(loc);
    const parts = segs.map(([a, b]) => [Math.max(0, a), Math.min(L, b)]).filter(([a, b]) => b > a).sort((x, y) => x[0] - y[0]);
    if (!parts.length) return [];
    const base = {
        type, strand,
        name: q.gene || q.locus_tag || q.label || q.standard_name || q.product || type,
        info: q.product || q.note || ''
    };
    if (type === 'CDS') {
        base.coding = true;
        if (/^[23]$/.test(q.codon_start || '')) base.phase = +q.codon_start - 1;
        if (q.transl_table) base.table = parseInt(q.transl_table, 10);
    }
    const covered = parts.reduce((t, [a, b]) => t + b - a, 0);
    const end = Math.max(...parts.map(p => p[1]));
    // a join across the origin of a circular sequence (e.g. join(9000..10000,1..200)): draw the pieces
    if (parts.length > 1 && end - parts[0][0] - covered > L / 2) return parts.map(([a, b]) => ({ ...base, start: a, end: b }));
    const f = { ...base, start: parts[0][0], end };
    if (parts.length > 1) {
        const blocks = [];
        for (const [a, b] of parts) {
            if (blocks.length && a <= blocks[blocks.length - 1]) blocks[blocks.length - 1] = Math.max(blocks[blocks.length - 1], b);
            else blocks.push(a, b);
        }
        if (blocks.length > 2) f.blocks = blocks;
    }
    return [f];
}

// GenBank (one or more records): name from LOCUS, sequence from ORIGIN, features from the
// FEATURES table (except 'source'). Returns { fasta ('' if no record has a sequence),
// annotation: Map record name -> features }.
function parseGenbank(text) {
    const out = [], annotation = new Map();
    let name = null, section = '', seq = [], raw = [], cur = null, qual = null, locusLen = 0;
    const endFeature = () => { if (cur) raw.push(cur); cur = null; qual = null; };
    const flush = () => {
        endFeature();
        if (name) {
            const s = seq.join('').toUpperCase();
            if (s) out.push(`>${name}\n${wrap80(s)}`);
            // features need the record length: the sequence, or the LOCUS line for annotation-only files
            const L = s.length || locusLen;
            const feats = !L ? [] : raw.filter(f => f.type !== 'source').flatMap(f => {
                const q = {};
                for (const [k, v] of f.q) if (!(k in q)) q[k] = v.replace(/^"|"$/g, '').replace(/""/g, '"');
                return genbankFeature(f.type, f.loc, q, L);
            });
            if (feats.length) annotation.set(name, feats);
        }
        name = null; section = ''; seq = []; raw = []; locusLen = 0;
    };
    for (const line of text.split(/\r?\n/)) {
        if (line.startsWith('LOCUS')) {
            flush();
            const t = line.split(/\s+/);
            name = t[1] || `record_${out.length + 1}`;
            locusLen = parseInt(t[2], 10) || 0; // "LOCUS  name  12345 bp ..."
            continue;
        }
        if (line.startsWith('//')) { flush(); continue; }
        if (/^[A-Z]/.test(line)) { // a new top-level keyword: FEATURES, ORIGIN, CONTIG, BASE COUNT, ...
            endFeature();
            section = line.startsWith('FEATURES') ? 'features' : line.startsWith('ORIGIN') ? 'origin' : '';
            continue;
        }
        if (section === 'origin') { seq.push(line.replace(/[^A-Za-z]/g, '')); continue; }
        if (section !== 'features') continue;
        const key = line.match(/^ {5}(\S+)\s+(.*)$/);
        if (key) { endFeature(); cur = { type: key[1], loc: key[2].trim(), q: [] }; continue; }
        if (!cur) continue;
        const body = line.trim();
        const qm = body.match(/^\/(\w+)(?:=(.*))?$/);
        if (qm) { qual = [qm[1], qm[2] ?? '']; if (qm[1] !== 'translation') cur.q.push(qual); continue; }
        if (qual) { if (qual[0] !== 'translation') qual[1] += ' ' + body; }  // continued qualifier value
        else cur.loc += body;                                                   // continued location
    }
    flush(); // last record without a closing //
    return { fasta: out.length ? out.join('\n') + '\n' : '', annotation };
}

// ---- SnapGene .dna (binary) ----
// The file is a series of packets: 1 byte type, 4 bytes big-endian length, data.
//   0x09: header, starts with 'SnapGene'
//   0x00: DNA: 1 flags byte (bit 0 = circular), then the sequence as ASCII
//   0x0A: features, XML: <Feature name type directionality(1 fwd, 2 rev)><Segment range="a-b"/>
//         <Q name="..."><V text="..."/></Q></Feature> (ranges 1-based inclusive; a > b wraps the origin)
function isSnapGene(bytes) {
    return bytes.length >= 13 && bytes[0] === 0x09 && new TextDecoder().decode(bytes.subarray(5, 13)) === 'SnapGene';
}

// bytes: Uint8Array of the whole file; name: the record (contig) name.
// Returns { fasta, annotation: Map name -> features }, as parseGenbank.
function parseSnapGene(bytes, name) {
    if (!isSnapGene(bytes)) throw new Error('not a SnapGene .dna file');
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const dec = new TextDecoder();
    let seq = '', featXml = null;
    for (let p = 0; p + 5 <= bytes.length;) {
        const type = bytes[p], len = view.getUint32(p + 1);
        const data = bytes.subarray(p + 5, p + 5 + len);
        if (type === 0x00 && !seq) seq = dec.decode(data.subarray(1)).replace(/[^A-Za-z]/g, '').toUpperCase();
        else if (type === 0x0A) featXml = dec.decode(data);
        p += 5 + len;
    }
    const annotation = new Map();
    if (!seq) return { fasta: '', annotation };
    const L = seq.length;
    if (featXml) {
        const doc = new DOMParser().parseFromString(featXml, 'application/xml');
        const feats = [];
        for (const f of doc.querySelectorAll('Feature')) {
            const type = f.getAttribute('type') || 'misc_feature';
            if (type === 'source') continue;
            const q = {};
            for (const qe of f.querySelectorAll(':scope > Q')) {
                const v = qe.querySelector('V');
                const val = v && (v.getAttribute('text') ?? v.getAttribute('int') ?? v.getAttribute('predef'));
                // texts can carry HTML markup (<html><body>...): keep the plain text
                if (val != null) q[qe.getAttribute('name')] = val.replace(/<[^>]*>/g, '').trim();
            }
            if (f.getAttribute('name')) q.label = f.getAttribute('name');
            // segments as a GenBank location, so the same code handles strands, joins and the origin
            const segs = [...f.querySelectorAll(':scope > Segment')].flatMap(s => {
                const m = (s.getAttribute('range') || '').match(/^(\d+)-(\d+)$/);
                if (!m) return [];
                const a = +m[1], b = +m[2];
                return a <= b ? [`${a}..${b}`] : [`${a}..${L}`, `1..${b}`]; // wraps the origin
            });
            if (!segs.length) continue;
            let loc = segs.length > 1 ? `join(${segs.join(',')})` : segs[0];
            if (f.getAttribute('directionality') === '2') loc = `complement(${loc})`;
            feats.push(...genbankFeature(type, loc, q, L));
        }
        if (feats.length) annotation.set(name, feats);
    }
    return { fasta: `>${name}\n${wrap80(seq)}\n`, annotation };
}

// ---- BED / GFF3 / GTF ----
function gffAttrs(s) {
    const a = {};
    for (const part of s.split(';')) {
        const p = part.trim();
        if (!p) continue;
        const m = p.match(/^([^=\s]+)\s*=\s*(.*)$/) || p.match(/^(\S+)\s+"?([^"]*)"?$/); // GFF3 key=value, GTF key "value"
        if (!m) continue;
        try { a[m[1]] = decodeURIComponent(m[2]); } catch { a[m[1]] = m[2]; }
    }
    return a;
}

// GFF colour attribute as IGV reads it: color=#rrggbb, #rgb or r,g,b
function gffColor(v) {
    if (!v) return undefined;
    v = v.trim();
    if (/^#([0-9a-f]{3}|[0-9a-f]{6})$/i.test(v)) return v;
    if (/^\d{1,3},\d{1,3},\d{1,3}$/.test(v)) return `rgb(${v})`;
    return undefined;
}

// Features of one contig from a BED, GFF3, GTF or GenBank file (by content, else file name).
// Returns { features (this contig only, 0-based half-open, clipped to contigLength), others: other seq names }
function parseFeatures(text, filename, contig, contigLength) {
    if (text.trimStart().startsWith('LOCUS')) { // GenBank: its FEATURES tables
        const gb = parseGenbank(text);
        return { features: gb.annotation.get(contig) || [], others: [...gb.annotation.keys()].filter(k => k !== contig) };
    }
    const gff = /\.(gff3?|gtf)(\.gz)?$/i.test(filename) || /^##gff-version/m.test(text.slice(0, 2000));
    const L = contigLength;
    const out = [], seqs = new Set();
    for (const line of text.split(/\r?\n/)) {
        if (!line.trim()) continue;
        if (line.startsWith('##FASTA') || line[0] === '>') break; // GFF3 with embedded sequences
        if (line[0] === '#' || /^(track|browser)\b/.test(line)) continue;
        let f = line.split('\t');
        if (f.length < 3) f = line.trim().split(/\s+/);
        if (f.length < 3) continue;
        seqs.add(f[0]);
        if (f[0] !== contig) continue;
        let feat;
        if (gff) {
            if (f.length < 9 || FEAT_SKIP_TYPES.has(f[2])) continue;
            const a = gffAttrs(f[8]);
            const gtf = !('ID' in a || 'Parent' in a) && 'transcript_id' in a;
            feat = {
                start: parseInt(f[3], 10) - 1, end: parseInt(f[4], 10), strand: f[6], type: f[2],
                name: a.Name || a.gene || a.gene_name || a.locus_tag || a.ID || a.gene_id || a.transcript_id || f[2],
                info: a.product || a.Note || a.description || '',
                color: gffColor(a.color || a.colour),
                // for exon grouping: GFF3 ID/Parent, GTF transcript_id
                id: gtf ? (f[2] === 'transcript' ? a.transcript_id : null) : a.ID,
                parents: gtf ? (f[2] === 'transcript' ? [] : [a.transcript_id]) : (a.Parent ? a.Parent.split(',') : []),
                gtf
            };
            if (f[2] === 'CDS') {
                feat.coding = true;
                if (/^[12]$/.test(f[7])) feat.phase = +f[7];
                if (a.transl_table) feat.table = parseInt(a.transl_table, 10);
            }
        } else {
            feat = { start: parseInt(f[1], 10), end: parseInt(f[2], 10), strand: f[5] || '.', type: 'BED', name: f[3] || '', info: '' };
            if (f[8] && /^\d+,\d+,\d+$/.test(f[8]) && f[8] !== '0,0,0') feat.color = `rgb(${f[8]})`;
            const n = parseInt(f[9], 10);
            if (n > 1 && f[10] && f[11]) { // BED12 blocks (exons)
                const sizes = f[10].split(',').map(Number), starts = f[11].split(',').map(Number);
                feat.blocks = [];
                for (let i = 0; i < n; i++) feat.blocks.push(feat.start + starts[i], feat.start + starts[i] + sizes[i]);
            }
            // BED8+: thickStart/thickEnd = coding part (thickStart == thickEnd: non-coding, all thin)
            const ts = parseInt(f[6], 10), te = parseInt(f[7], 10);
            if (f.length >= 8 && te >= ts) {
                feat.thick = [ts, te];
                if (f.length >= 12 && te > ts) feat.coding = true; // BED12 with a coding part (genePred-like)
                if (!feat.blocks) feat.blocks = [feat.start, feat.end]; // single exon: drawn by the block path
            }
        }
        if (!(feat.end > feat.start)) continue;
        feat.start = Math.max(0, feat.start); feat.end = Math.min(L, feat.end);
        if (feat.end > feat.start) out.push(feat);
    }
    seqs.delete(contig);
    return { features: gff ? groupExons(out) : out, others: [...seqs] };
}

// Join transcript parts into their parent (GFF3 Parent=, GTF transcript_id): exons become the
// parent's blocks (or several CDS pieces when there are no exons), the CDS extent becomes its
// thick (coding) part, and the parts themselves are dropped from the track.
// A gene with a single CDS (typical bacterial annotation) is left as it is.
const PART_TYPES = new Set(['exon', 'CDS', 'five_prime_UTR', 'three_prime_UTR', 'UTR', '5UTR', '3UTR',
    'start_codon', 'stop_codon', 'intron']);
function groupExons(feats) {
    const byId = new Map();
    for (const f of feats) if (f.id && !PART_TYPES.has(f.type) && !byId.has(f.id)) byId.set(f.id, f);
    const kids = new Map(); // parent id -> { exon: [], CDS: [], all: [] }
    for (const f of feats) {
        if (!PART_TYPES.has(f.type)) continue;
        for (const p of f.parents) {
            if (!kids.has(p)) kids.set(p, { exon: [], CDS: [], all: [] });
            const k = kids.get(p);
            if (f.type === 'exon') k.exon.push(f); else if (f.type === 'CDS') k.CDS.push(f);
            k.all.push(f);
        }
    }
    const drop = new Set(), added = [];
    for (const [pid, k] of kids) {
        const parts = k.exon.length ? k.exon : k.CDS.length > 1 ? k.CDS : null;
        if (!parts) continue;
        let parent = byId.get(pid);
        if (!parent) {
            if (!parts[0].gtf) continue; // GFF3 part whose parent is missing: keep it as is
            // GTF without transcript lines: make the transcript from its parts
            parent = { start: Infinity, end: 0, strand: parts[0].strand, type: 'transcript', name: pid, info: '', color: parts[0].color };
            byId.set(pid, parent); added.push(parent);
        }
        // merge the parts into sorted, non-overlapping blocks
        const iv = parts.map(p => [p.start, p.end]).sort((a, b) => a[0] - b[0]);
        const blocks = [];
        for (const [s, e] of iv) {
            if (blocks.length && s <= blocks[blocks.length - 1]) blocks[blocks.length - 1] = Math.max(blocks[blocks.length - 1], e);
            else blocks.push(s, e);
        }
        parent.blocks = blocks;
        parent.start = Math.min(parent.start, blocks[0]);
        parent.end = Math.max(parent.end, blocks[blocks.length - 1]);
        if (k.CDS.length) {
            parent.thick = [Math.min(...k.CDS.map(c => c.start)), Math.max(...k.CDS.map(c => c.end))];
            parent.coding = true;
            // phase of the CDS part at the 5' end of the transcript
            const first = k.CDS.reduce((x, c) => (parent.strand === '-' ? c.end > x.end : c.start < x.start) ? c : x);
            if (first.phase) parent.phase = first.phase;
            if (first.table) parent.table = first.table;
            if (!parent.info) parent.info = k.CDS.find(c => c.info)?.info || '';
        }
        for (const p of k.all) drop.add(p);
    }
    // features without a colour take their parent's (e.g. an mRNA under a coloured gene)
    for (const f of feats) {
        const p = !f.color && f.parents?.length && byId.get(f.parents[0]);
        if (p?.color) f.color = p.color;
    }
    return feats.filter(f => !drop.has(f)).concat(added);
}

// ---- coding sequences: translation and variant effects (reads view) ----
// Standard genetic code (NCBI table 1; table 11, bacteria, has the same amino acids)
const CODON_AA = (() => {
    const aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG', b = 'TCAG', m = new Map();
    let i = 0;
    for (const x of b) for (const y of b) for (const z of b) m.set(x + y + z, aa[i++]);
    return m;
})();
// tables that read TGA as Trp (4: Mycoplasma/Spiroplasma, 2/3/5/9/13/14/21: mitochondria)
const TGA_TRP = new Set([2, 3, 4, 5, 9, 13, 14, 21]);
const START_CODONS = new Set(['ATG', 'GTG', 'TTG']); // translated as M when they open the CDS
const COMPLEMENT = { A: 'T', C: 'G', G: 'C', T: 'A' };

// Coding model of a feature, cached on it (null if not coding):
//   segs: coding segments in genome order [[a, b), ...], offs: coding offset at each segment's
//   start, len: coding length, rev: minus strand, phase: bases before the first codon, table
function cdsModel(f) {
    if (f._cds !== undefined) return f._cds;
    let m = null;
    if (f.coding) {
        const b = f.blocks || [f.start, f.end];
        const [t0, t1] = f.thick || [f.start, f.end];
        const segs = [], offs = [];
        let len = 0;
        for (let i = 0; i < b.length; i += 2) {
            const a = Math.max(b[i], t0), e = Math.min(b[i + 1], t1);
            if (e > a) { segs.push([a, e]); offs.push(len); len += e - a; }
        }
        const phase = f.phase || 0;
        if (len - phase >= 3) m = { segs, offs, len, rev: f.strand === '-', phase, table: f.table || 1 };
    }
    Object.defineProperty(f, '_cds', { value: m, configurable: true }); // not enumerable: not copied or saved
    return m;
}

// Coding offset of genome position p, counted in the direction of translation (-1: not coding)
function cdsOffset(m, p) {
    for (let k = 0; k < m.segs.length; k++) {
        const [a, e] = m.segs[k];
        if (p >= a && p < e) { const o = m.offs[k] + p - a; return m.rev ? m.len - 1 - o : o; }
    }
    return -1;
}
// Genome position of coding offset c
function cdsPos(m, c) {
    const o = m.rev ? m.len - 1 - c : c;
    let k = m.segs.length - 1;
    while (k > 0 && m.offs[k] > o) k--;
    return m.segs[k][0] + o - m.offs[k];
}
// Codon k (0-based) as read by the ribosome, from the reference sequence; null past the end
function cdsCodon(m, ref, k) {
    const c0 = m.phase + 3 * k;
    if (k < 0 || c0 + 3 > m.len) return null;
    let s = '';
    for (let j = 0; j < 3; j++) {
        const b = ref[cdsPos(m, c0 + j)];
        s += m.rev ? (COMPLEMENT[b] || 'N') : b;
    }
    return s;
}
// Amino acid of a codon ('X' with ambiguous bases); the first codon of a complete CDS is M
function codonAA(m, codon, k) {
    if (k === 0 && m.phase === 0 && START_CODONS.has(codon)) return 'M';
    if (codon === 'TGA' && TGA_TRP.has(m.table)) return 'W';
    return CODON_AA.get(codon) || 'X';
}

// Effects of a variant on the features `feats` that overlap it (the caller finds them), and
// `near`: coding features whose start is close downstream (for 'upstream').
// v: { pos, alt: base | '-' (deletion of the bases [pos, pos + delLen)) | 'ins' (insLen bases after pos) }
// Returns [{ gene, kind, impact: 'high' | 'moderate' | 'low' | 'modifier', change ('p.K12E'), codons ('AAG>GAG'),
//   k (0-based codon hit, -1 if none), aa (amino acid after the change, or 'fs' / 'del' / 'ins' / '?') }]
const UPSTREAM_BP = 200;
function variantEffects(v, feats, near, ref, delLen = 1) {
    const out = [];
    const add = (f, kind, impact, change = '', codons = '', k = -1, aa = '') => out.push({ gene: f.name || f.type, kind, impact, change, codons, k, aa });
    for (const f of feats) {
        const m = cdsModel(f);
        if (!m) continue;
        const aaAt = c => { const k = Math.floor((c - m.phase) / 3), cod = cdsCodon(m, ref, k); return cod ? codonAA(m, cod, k) : '?'; };
        if (v.alt === 'ins') {
            const c1 = cdsOffset(m, v.pos), c2 = cdsOffset(m, v.pos + 1);
            if (c1 < 0 || c2 < 0 || Math.abs(c1 - c2) !== 1) continue; // not between two coding bases
            const c = Math.max(c1, c2); // first coding base after the insertion
            if (c - m.phase < 0) { add(f, 'coding, incomplete codon', 'moderate'); continue; }
            const k = Math.floor((c - m.phase) / 3), n = v.insLen || 0;
            if (n % 3) add(f, `frameshift (+${n} bp)`, 'high', `p.${aaAt(c)}${k + 1}fs`, '', k, 'fs');
            else add(f, `in-frame insertion (+${n} bp)`, 'moderate', `p.${k + 1}ins${n / 3}`, '', k, 'ins');
            continue;
        }
        if (v.alt === '-') {
            const cs = [];
            for (let p = v.pos; p < v.pos + delLen; p++) { const c = cdsOffset(m, p); if (c >= 0) cs.push(c); }
            if (!cs.length) continue;
            const c = Math.min(...cs), k = Math.floor((c - m.phase) / 3);
            if (c - m.phase < 0) { add(f, 'coding, incomplete codon', 'moderate'); continue; }
            if (k === 0 && m.phase === 0) add(f, `start lost (−${cs.length} bp)`, 'high', 'p.M1?', '', k, '?');
            else if (cs.length % 3) add(f, `frameshift (−${cs.length} bp)`, 'high', `p.${aaAt(c)}${k + 1}fs`, '', k, 'fs');
            else add(f, `in-frame deletion (−${cs.length} bp)`, 'moderate', `p.${aaAt(c)}${k + 1}del${cs.length > 3 ? `${cs.length / 3}` : ''}`, '', k, 'del');
            continue;
        }
        const c = cdsOffset(m, v.pos);
        if (c < 0) continue;
        if (c - m.phase < 0) { add(f, 'coding, incomplete codon', 'moderate'); continue; }
        const k = Math.floor((c - m.phase) / 3), j = (c - m.phase) % 3;
        const refC = cdsCodon(m, ref, k);
        if (!refC) { add(f, 'coding, incomplete codon', 'moderate'); continue; }
        const altC = refC.slice(0, j) + (m.rev ? COMPLEMENT[v.alt] : v.alt) + refC.slice(j + 1);
        const codons = `${refC}>${altC}`;
        const ra = codonAA(m, refC, k);
        if (k === 0 && m.phase === 0 && START_CODONS.has(refC)) {
            if (START_CODONS.has(altC)) add(f, 'synonymous (start codon)', 'low', 'p.M1=', codons, k, 'M');
            else add(f, 'start lost', 'high', 'p.M1?', codons, k, '?');
            continue;
        }
        const aa = codonAA(m, altC, k);
        if (aa === ra) add(f, 'synonymous', 'low', `p.${ra}${k + 1}=`, codons, k, aa);
        else if (aa === '*') add(f, 'nonsense', 'high', `p.${ra}${k + 1}*`, codons, k, aa);
        else if (ra === '*') add(f, 'stop lost', 'high', `p.*${k + 1}${aa}ext`, codons, k, aa);
        else add(f, 'missense', 'moderate', `p.${ra}${k + 1}${aa}`, codons, k, aa);
    }
    if (out.length) return out;
    // not in a coding part: intron/UTR of a coding feature, another feature, upstream of a CDS
    for (const f of feats) {
        if (!cdsModel(f)) continue;
        const inBlock = !f.blocks || f.blocks.some((b, i) => i % 2 === 0 && v.pos >= b && v.pos < f.blocks[i + 1]);
        add(f, inBlock ? 'UTR' : 'intron', 'modifier');
    }
    if (out.length) return out;
    const other = feats.filter(f => f.type !== 'gene');
    for (const f of (other.length ? other : feats)) add(f, f.type === 'BED' ? 'in feature' : `in ${f.type}`, 'modifier');
    if (out.length) return out;
    for (const f of near) {
        const m = cdsModel(f);
        if (!m) continue;
        const d = m.rev ? v.pos - (f.end - 1) : f.start - v.pos;
        if (d > 0 && d <= UPSTREAM_BP) add(f, `upstream (−${d} bp)`, 'modifier');
    }
    return out.length ? out : [{ gene: '', kind: 'intergenic', impact: 'modifier', change: '', codons: '' }];
}
