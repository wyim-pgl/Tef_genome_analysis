#!/usr/bin/env python3
"""Conservative curated v2 of the PI-494237 hap1/hap2 assemblies.

Works at the AGP level: every v1 AGP line (component or gap) is a *part* with v1 object
coordinates and raw-contig coordinates. Edits (move / detach / remove / trim / mask) rearrange
parts; the v2 FASTA is realised from v1 sequence slices, so every v2 base has a traceable v1
origin. Coordinates are 1-based inclusive unless a name says otherwise.

Subcommands
  plan      AGP + action inputs -> layout JSON + v2 action table   (no sequence needed)
  build     layout + v1 FASTA -> v2 FASTA, organelle_removed.fa, v2 AGP, crosswalk, validation
  lift      layout + GFF3/GTF/BED -> lifted files (v2 genome + organelle_removed) + failures
  genes     v1 GFF3 + lifted GFF3 -> per-gene change table
  cds       v1 FASTA+GFF3 vs v2 FASTA(+removed)+lifted GFF3 -> per-transcript CDS/protein identity
"""
import argparse
import copy
import gzip
import hashlib
import json
import re
import sys
from bisect import bisect_right
from collections import OrderedDict, defaultdict

GAP_NEW = dict(gap_type="contig", linkage="yes", evidence="map")   # same as every v1 AGP gap
GAP_LEN = 100
CUT_RE = re.compile(r"^(h[12]tg\d+[lc])_(\d+)_(\d+)$")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


# ----------------------------------------------------------------------------------------- io
def xopen(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path, strip_prefix=""):
    seqs, order, name, buf = {}, [], None, []
    with xopen(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                if strip_prefix and name.startswith(strip_prefix):
                    name = name[len(strip_prefix):]
                order.append(name)
                buf = []
            else:
                buf.append(line.strip().upper())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs, order


def write_fasta(fh, name, seq, width=60):
    fh.write(f">{name}\n")
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def read_tsv(path):
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(hdr, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]


# ---------------------------------------------------------------------------------------- AGP
def rename_object(name, hap):
    """Group-AGP object name -> release FASTA name (verified zero-preserving rule)."""
    m = re.match(r"^Chr(\d+[AB])$", name)
    if m:
        return f"Teff{hap}H{m.group(1)}"
    if name.startswith(f"h{hap}tg"):
        return f"un{hap}h" + name[len(f"h{hap}tg"):]
    raise ValueError(f"unexpected AGP object name {name}")


def raw_coords(comp, cb, ce):
    """AGP component -> (raw contig, raw_beg, raw_end), 1-based inclusive on the raw contig.

    Cut IDs use two encodings, told apart by the declared length L (= ce - cb + 1 with cb = 1):
    suffix end - start + 1 == L -> 1-based inclusive; suffix end - start == L -> 0-based
    half-open (agp_component_followup: 494 / 125 cuts, zero exceptions)."""
    m = CUT_RE.match(comp)
    if not m:
        return comp, cb, ce
    if cb != 1:
        raise ValueError(f"cut component {comp} with component_beg {cb} != 1")
    contig, s, e = m.group(1), int(m.group(2)), int(m.group(3))
    L = ce - cb + 1
    if e - s + 1 == L:
        base = s
    elif e - s == L:
        base = s + 1
    else:
        raise ValueError(f"cut {comp}: suffix span matches neither encoding for length {L}")
    return contig, base, base + L - 1


def new_part(**kw):
    p = dict(kind="W", length=0, v1_seq=None, v1_start=None, v1_end=None, rel="+", comp=None,
             raw_beg=None, raw_end=None, raw_orient=None, v1_comp=None, gap_type=None,
             linkage=None, evidence=None, category="kept", action="none", note="")
    p.update(kw)
    return p


def parse_agp(path, hap):
    """-> OrderedDict object -> [part]; parts carry v1 coordinates (object coords)."""
    objs = OrderedDict()
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            obj = rename_object(f[0], hap)
            b, e = int(f[1]), int(f[2])
            parts = objs.setdefault(obj, [])
            exp = parts[-1]["v1_end"] + 1 if parts else 1
            if b != exp:
                raise ValueError(f"{obj}: AGP line starts at {b}, expected {exp}")
            if f[4] in ("N", "U"):
                L = int(f[5])
                if L != e - b + 1:
                    raise ValueError(f"{obj}: gap length mismatch at {b}")
                parts.append(new_part(kind="N", length=L, v1_seq=obj, v1_start=b, v1_end=e,
                                      gap_type=f[6], linkage=f[7], evidence=f[8] if len(f) > 8 else "na",
                                      v1_comp=f"gap:{b}"))
            else:
                cb, ce, orient = int(f[6]), int(f[7]), f[8]
                if ce - cb != e - b:
                    raise ValueError(f"{obj}: component length mismatch at {b}")
                contig, rb, re_ = raw_coords(f[5], cb, ce)
                parts.append(new_part(kind="W", length=e - b + 1, v1_seq=obj, v1_start=b, v1_end=e,
                                      comp=contig, raw_beg=rb, raw_end=re_, raw_orient=orient,
                                      v1_comp=f[5]))
    return objs


def flip(p):
    p = dict(p)
    p["rel"] = "-" if p["rel"] == "+" else "+"
    if p["raw_orient"]:
        p["raw_orient"] = "-" if p["raw_orient"] == "+" else "+"
    return p


def obj_len(parts):
    return sum(p["length"] for p in parts)


# ------------------------------------------------------------------------------------ editing
class Layout:
    """Mutable v2 layout for one haplotype."""

    def __init__(self, hap, objs, v1_lengths=None):
        self.hap = hap
        self.v1 = copy.deepcopy(objs)
        self.objs = copy.deepcopy(objs)
        self.v1_order = list(objs)
        if v1_lengths:
            for o, L in v1_lengths.items():
                if o in objs and obj_len(objs[o]) != L:
                    raise ValueError(f"{o}: AGP length {obj_len(objs[o])} != FASTA length {L}")
        self.removed = OrderedDict()   # record id -> [parts]  (organelle_removed.fa)
        self.dropped = []              # parts with no v2 position (removed gaps, trimmed bases)
        self.detached = []             # parts to become new unplaced records
        self.log = []

    # -- lookup
    def find(self, v1_comp):
        hits = [(o, i) for o, ps in self.objs.items() for i, p in enumerate(ps)
                if p["v1_comp"] == v1_comp and p["kind"] == "W"]
        if len(hits) != 1:
            raise KeyError(f"component {v1_comp}: {len(hits)} hits in current layout")
        return hits[0]

    def pop(self, v1_comp):
        o, i = self.find(v1_comp)
        return o, self.objs[o].pop(i)

    @staticmethod
    def is_chrom(name):
        return name.startswith("Teff")

    # -- operations
    def remove_organellar(self, v1_comp, reason):
        o, p = self.pop(v1_comp)
        if not self.is_chrom(o):
            raise ValueError(f"{v1_comp} is not on a chromosome")
        p.update(category="removed_organellar", action="remove_organellar", note=reason)
        rid = f"{p['v1_seq']}_{p['v1_start']}_{p['v1_end']}_organellar"
        self.removed[rid] = [p]
        self.log.append(("remove_organellar", v1_comp, o, rid))

    def remove_organellar_segment(self, seq, start0, end, reason):
        """Organellar-segment table interval (0-based start, end) -> must be whole components."""
        comps = [p for p in self.objs[seq] if p["kind"] == "W"
                 and p["v1_start"] > start0 and p["v1_end"] <= end]
        if not comps or comps[0]["v1_start"] != start0 + 1 or comps[-1]["v1_end"] != end:
            raise ValueError(f"segment {seq}:{start0}-{end} does not coincide with AGP components")
        covered = sum(p["length"] for p in comps)
        inner_gaps = sum(p["length"] for p in self.objs[seq] if p["kind"] == "N"
                         and p["v1_start"] > start0 and p["v1_end"] <= end)
        if covered + inner_gaps != end - start0:
            raise ValueError(f"segment {seq}:{start0}-{end} not tiled by components and gaps")
        for p in comps:
            self.remove_organellar(p["v1_comp"], reason)

    def remove_unplaced(self, name, reason):
        ps = self.objs.pop(name)
        for p in ps:
            p.update(category="removed_organellar", action="remove_organellar", note=reason)
        self.removed[name] = ps
        self.log.append(("remove_unplaced", name, name, name))

    def detach(self, v1_comp, reason):
        o, p = self.pop(v1_comp)
        if p["raw_orient"] == "-":           # unplaced records are emitted in raw orientation
            p = flip(p)
        p.update(action="detach", note=reason)
        self.detached.append(p)
        self.log.append(("detach", v1_comp, o, ""))

    def move(self, v1_comp, anchor, side, raw_orient, reason, action="relocate"):
        o, p = self.pop(v1_comp)
        if p["raw_orient"] != raw_orient:
            p = flip(p)
        p.update(action=action, note=reason)
        ao, ai = self.find(anchor)
        gap = new_part(kind="N", length=GAP_LEN, category="new_gap", action="new_gap",
                       note=f"join for {v1_comp}", **GAP_NEW)
        if side == "before":
            self.objs[ao][ai:ai] = [p, gap]
        elif side == "after":
            self.objs[ao][ai + 1:ai + 1] = [gap, p]
        else:
            raise ValueError(side)
        self.log.append((action, v1_comp, o, f"{ao} {side} {anchor}"))

    def _locate(self, seq, pos):
        for i, p in enumerate(self.objs[seq]):
            if p["v1_seq"] == seq and p["v1_start"] <= pos <= p["v1_end"]:
                return i, p
        raise KeyError(f"{seq}:{pos} not in an unedited part")

    def mask(self, seq, start, end, reason):
        """N-mask v1 interval [start, end] inside one component; coordinates are preserved."""
        i, p = self._locate(seq, start)
        if p["kind"] != "W" or end > p["v1_end"] or p["rel"] != "+":
            raise ValueError(f"mask {seq}:{start}-{end} must lie inside one unmoved component")
        a, b = start - p["v1_start"], p["v1_end"] - end   # bases kept left / right in v1 orientation

        def sub(off, L):     # sub-part at v1 offset off (0-based within part), length L
            q = dict(p)
            q.update(v1_start=p["v1_start"] + off, v1_end=p["v1_start"] + off + L - 1, length=L)
            if p["raw_orient"] == "+":
                q.update(raw_beg=p["raw_beg"] + off, raw_end=p["raw_beg"] + off + L - 1)
            else:
                q.update(raw_end=p["raw_end"] - off, raw_beg=p["raw_end"] - off - L + 1)
            return q

        m = sub(a, end - start + 1)
        m.update(kind="N", category="masked_adaptor", action="mask_adaptor", note=reason,
                 gap_type="contamination", linkage="no", evidence="na")
        new = ([sub(0, a)] if a else []) + [m] + ([sub(a + m["length"], b)] if b else [])
        self.objs[seq][i:i + 1] = new
        self.log.append(("mask_adaptor", f"{seq}:{start}-{end}", seq, p["v1_comp"]))

    def trim_end(self, seq, start, end, reason):
        """Trim a terminal v1 interval (5' or 3' end of an unedited sequence)."""
        L = obj_len(self.v1[seq])
        if start == 1:
            i, p = 0, self.objs[seq][0]
        elif end == L:
            i, p = len(self.objs[seq]) - 1, self.objs[seq][-1]
        else:
            raise ValueError(f"trim {seq}:{start}-{end} is not terminal")
        if p["kind"] != "W" or not (p["v1_start"] <= start and end <= p["v1_end"]) or p["rel"] != "+":
            raise ValueError(f"trim {seq}:{start}-{end} must lie inside one unmoved terminal component")
        n = end - start + 1
        cut = dict(p)
        cut.update(v1_start=start, v1_end=end, length=n, category="trimmed_adaptor",
                   action="trim_adaptor", note=reason)
        keep = dict(p)
        keep["length"] = p["length"] - n
        five = start == 1
        if five:
            keep["v1_start"] = end + 1
        else:
            keep["v1_end"] = start - 1
        # raw side: v1 5' end == raw_beg when raw_orient '+'
        if (p["raw_orient"] == "+") == five:
            keep["raw_beg"] = p["raw_beg"] + n
            cut.update(raw_beg=p["raw_beg"], raw_end=p["raw_beg"] + n - 1)
        else:
            keep["raw_end"] = p["raw_end"] - n
            cut.update(raw_beg=p["raw_end"] - n + 1, raw_end=p["raw_end"])
        self.objs[seq][i] = keep
        self.dropped.append(cut)
        self.log.append(("trim_adaptor", f"{seq}:{start}-{end}", seq, p["v1_comp"]))

    # -- finishing
    def cleanup_gaps(self):
        """Drop leading/trailing gaps and collapse consecutive gaps (keeping a v1 gap if any)."""
        for o in list(self.objs):
            ps, out = self.objs[o], []
            for p in ps:
                if p["kind"] == "N" and p["category"] != "masked_adaptor" and out and \
                        out[-1]["kind"] == "N" and out[-1]["category"] != "masked_adaptor":
                    prev = out[-1]
                    # keep the v1 gap, drop the new or second one
                    if prev["v1_seq"] is None and p["v1_seq"] is not None:
                        out[-1] = p
                        self._drop_gap(prev)
                    else:
                        self._drop_gap(p)
                    continue
                out.append(p)
            while out and out[0]["kind"] == "N" and out[0]["category"] != "masked_adaptor":
                self._drop_gap(out.pop(0))
            while out and out[-1]["kind"] == "N" and out[-1]["category"] != "masked_adaptor":
                self._drop_gap(out.pop())
            if not out:
                raise ValueError(f"{o} became empty")
            self.objs[o] = out

    def _drop_gap(self, p):
        if p["v1_seq"] is not None:
            p = dict(p)
            p.update(category="removed_gap", action="remove_gap")
            self.dropped.append(p)

    def finalize(self):
        self.cleanup_gaps()
        prefix = f"un{self.hap}h_v2_"
        rank = {o: i for i, o in enumerate(self.v1_order)}
        self.detached.sort(key=lambda p: (rank[p["v1_seq"]], p["v1_start"]))
        self.new_names = OrderedDict()
        for k, p in enumerate(self.detached, 1):
            name = f"{prefix}{k:03d}"
            self.objs[name] = [p]
            self.new_names[name] = p
        return self


# ---------------------------------------------------------------------------- plan from inputs
def build_plan(hap, agp_path, final_actions, move_spec, organelle_by_seq, organellar_segments,
               adaptor_report, extra_segments, extra_detach, v1_lengths=None):
    lay = Layout(hap, parse_agp(agp_path, hap), v1_lengths)
    tag = f"h{hap}"
    acts = [r for r in final_actions if r["asm"] == tag]

    def comp_of(r):
        return r["region_id"][len(r["candidate"]) + 1:]

    actions = []   # v2 action table rows

    # adaptors first (in v1 coordinates)
    removed_unplaced = {r["seqid"] for r in organelle_by_seq if r["class"] == "ORGANELLE_WHOLE"
                        and not r["seqid"].startswith("Teff")}
    for r in adaptor_report:
        seq, L = r["accession"], int(r["length"])
        s, e = map(int, r["range"].split(".."))
        if seq in removed_unplaced:
            actions.append(dict(hap=hap, unit=f"{seq}:{s}-{e}", action="adaptor_in_removed_organellar",
                                source="FCS-adaptor", lines="", target="-", note="contig removed as ORGANELLE_WHOLE; record kept unmodified in organelle_removed.fa"))
            continue
        if s == 1 or e == L:
            lay.trim_end(seq, s, e, "FCS-adaptor terminal PacBio blunt adapter")
            actions.append(dict(hap=hap, unit=f"{seq}:{s}-{e}", action="trim_adaptor",
                                source="FCS-adaptor", lines="", target="-", note=f"{e - s + 1} bp"))
        else:
            lay.mask(seq, s, e, "FCS-adaptor internal PacBio blunt adapter (assembly artifact)")
            actions.append(dict(hap=hap, unit=f"{seq}:{s}-{e}", action="mask_adaptor",
                                source="FCS-adaptor", lines="", target="-", note=f"{e - s + 1} bp N-masked"))

    # organellar removals on chromosomes
    for r in acts:
        if r["action"] == "remove_organellar":
            lay.remove_organellar(comp_of(r), "final_actions remove_organellar")
            actions.append(dict(hap=hap, unit=comp_of(r), action="remove_organellar",
                                source=r["region_id"], lines=r["independent_lines"], target="organelle_removed.fa", note=""))
    segs = {(s["seqid"], s["seg_index"]): s for s in organellar_segments}
    for seq, idx in extra_segments:
        s = segs[(seq, str(idx))]
        before = len(lay.removed)
        lay.remove_organellar_segment(seq, int(s["start"]), int(s["end"]),
                                      f"terminal plastid segment {seq} seg {idx} (archive_preflight)")
        for rid in list(lay.removed)[before:]:
            actions.append(dict(hap=hap, unit=lay.removed[rid][0]["v1_comp"], action="remove_organellar",
                                source=f"organellar_segments {seq} seg {idx}", lines="",
                                target="organelle_removed.fa", note=f"{s['seg_len']} bp, cp {s['cp_bp']}"))
    for name in sorted(removed_unplaced):
        if name not in lay.objs:
            raise KeyError(f"ORGANELLE_WHOLE {name} not in AGP")
        lay.remove_unplaced(name, "ORGANELLE_WHOLE unplaced contig (archive_preflight)")
    actions.append(dict(hap=hap, unit=f"{len(removed_unplaced)} unplaced contigs", action="remove_organellar_unplaced",
                        source="organelle_by_seq ORGANELLE_WHOLE", lines="", target="organelle_removed.fa", note=""))

    # moves (explicit anchors), in spec order
    spec = [m for m in move_spec if m["hap"] == str(hap)]
    for m in spec:
        lay.move(m["unit"], m["anchor"], m["side"], m["raw_orient"], m["source"], action=m["action"])
        actions.append(dict(hap=hap, unit=m["unit"], action=m["action"], source=m["source"],
                            lines=m["lines"], target=f"{m['side']} {m['anchor']} ({m['raw_orient']})", note=m["note"]))
    moved = {m["unit"] for m in spec}

    # detach: Hi-C-only relocations (< 2 lines) and explicit extras
    for r in acts:
        c = comp_of(r)
        if r["action"] == "relocate" and int(r["independent_lines"]) < 2:
            lay.detach(c, f"Hi-C-only relocate to {r['target']} not applied (<2 lines)")
            actions.append(dict(hap=hap, unit=c, action="detach", source=r["region_id"],
                                lines=r["independent_lines"], target="unplaced", note=f"proposed {r['target']}"))
        elif r["action"] in ("relocate", "reorder") and c not in moved:
            raise ValueError(f"{c}: >=2-line {r['action']} without a move spec")
        elif r["action"] == "keep":
            actions.append(dict(hap=hap, unit=c, action="keep", source=r["region_id"],
                                lines=r["independent_lines"], target="unchanged", note=r["note"]))
        elif r["action"] == "undetermined" and c not in extra_detach:
            actions.append(dict(hap=hap, unit=c, action="undetermined_unchanged", source=r["region_id"],
                                lines=r["independent_lines"], target="unchanged", note=r["note"]))
    for c, why in extra_detach.items():
        lay.detach(c, why)
        actions.append(dict(hap=hap, unit=c, action="detach", source="coordinator decision", lines="0",
                            target="unplaced", note=why))
    lay.finalize()
    for name, p in lay.new_names.items():
        for a in actions:
            if a["unit"] == p["v1_comp"] and a["action"] == "detach":
                a["target"] = name
    return lay, actions


# ------------------------------------------------------------------------------- coordinates
def assign_v2(lay):
    """Annotate every part with v2 file/seq/start/end; return crosswalk rows."""
    rows = []
    for o, ps in lay.objs.items():
        pos = 1
        for p in ps:
            p.update(v2_file="genome", v2_seq=o, v2_start=pos, v2_end=pos + p["length"] - 1)
            pos += p["length"]
    for rid, ps in lay.removed.items():
        pos = 1
        for p in ps:
            p.update(v2_file="organelle_removed", v2_seq=rid, v2_start=pos, v2_end=pos + p["length"] - 1)
            pos += p["length"]
    for p in lay.dropped:
        p.update(v2_file="none", v2_seq="", v2_start="", v2_end="")
    allp = [p for ps in lay.objs.values() for p in ps] + \
           [p for ps in lay.removed.values() for p in ps] + lay.dropped
    for p in allp:
        if p["v1_seq"] is None:
            continue
        cat = p["category"]
        if cat == "kept":
            same = p["v2_seq"] == p["v1_seq"] and p["rel"] == "+"
            cat = "kept" if same and p["v2_start"] == p["v1_start"] else ("shifted" if same else "moved")
        p["status"] = cat
        rows.append(p)
    rows.sort(key=lambda p: (lay.v1_order.index(p["v1_seq"]), p["v1_start"]))
    return rows


CW_COLS = ["v1_seq", "v1_start", "v1_end", "kind", "length", "v1_comp", "comp", "raw_beg", "raw_end",
           "v2_file", "v2_seq", "v2_start", "v2_end", "rel", "status", "action", "note"]


def crosswalk_index(rows):
    idx = defaultdict(list)
    for p in rows:
        if p["v2_file"] != "none":
            idx[p["v1_seq"]].append((p["v1_start"], p["v1_end"], p))
    for v in idx.values():
        v.sort(key=lambda t: t[0])
    return {k: ([t[0] for t in v], v) for k, v in idx.items()}


def map_point(index, seq, x):
    """v1 (seq, x) -> (v2_file, v2_seq, v2_x, rel) or None."""
    if seq not in index:
        return None
    starts, v = index[seq]
    i = bisect_right(starts, x) - 1
    if i < 0:
        return None
    s, e, p = v[i]
    if x > e:
        return None
    off = x - s
    v2x = p["v2_start"] + off if p["rel"] == "+" else p["v2_end"] - off
    return p["v2_file"], p["v2_seq"], v2x, p["rel"]


def map_interval(index, seq, start, end):
    a, b = map_point(index, seq, start), map_point(index, seq, end)
    if a is None or b is None:
        return None, "unmapped"
    if a[:2] != b[:2] or a[3] != b[3]:
        return None, "split"
    s, e = sorted((a[2], b[2]))
    if e - s != end - start:
        return None, "split"
    return (a[0], a[1], s, e, a[3]), "ok"


# --------------------------------------------------------------------------------------- build
def part_seq(p, v1):
    if p["kind"] == "N" and p["v1_seq"] is None:
        return "N" * p["length"]
    s = v1[p["v1_seq"]][p["v1_start"] - 1:p["v1_end"]]
    if p["category"] == "masked_adaptor":
        return "N" * p["length"]
    return s if p["rel"] == "+" else revcomp(s)


def realise(lay, v1):
    v2 = OrderedDict((o, "".join(part_seq(p, v1) for p in ps)) for o, ps in lay.objs.items())
    rm = OrderedDict((r, "".join(part_seq(p, v1) for p in ps)) for r, ps in lay.removed.items())
    return v2, rm


def v2_order(lay):
    chroms = [o for o in lay.v1_order if o in lay.objs and lay.is_chrom(o)]
    unpl = [o for o in lay.v1_order if o in lay.objs and not lay.is_chrom(o)]
    return chroms + unpl + list(lay.new_names)


def agp_lines(lay):
    out = []
    for o in v2_order(lay):
        for k, p in enumerate(lay.objs[o], 1):
            f = [o, p["v2_start"], p["v2_end"], k]
            if p["kind"] == "N":
                f += ["N" if p["category"] == "masked_adaptor" else "U", p["length"], p["gap_type"],
                      p["linkage"], p["evidence"]]
            else:
                f += ["W", p["comp"], p["raw_beg"], p["raw_end"], p["raw_orient"]]
            out.append("\t".join(map(str, f)))
    return out


def validate(lay, rows, v1, v2, rm):
    """Every v1 base accounted for exactly once, sequence identity for every placed part."""
    res = dict(errors=[])
    err = res["errors"]
    tiles = defaultdict(list)
    for p in rows:
        tiles[p["v1_seq"]].append((p["v1_start"], p["v1_end"]))
    for o in lay.v1_order:
        L = len(v1[o])
        t = sorted(tiles[o])
        pos = 1
        for s, e in t:
            if s != pos:
                err.append(f"{o}: tiling breaks at {pos} (next {s})")
                break
            pos = e + 1
        if pos != L + 1:
            err.append(f"{o}: tiling ends at {pos - 1}, length {L}")
    status = defaultdict(int)
    for p in rows:
        status[(p["kind"], p["status"])] += p["length"]
        if p["v2_file"] == "none":
            continue
        tgt = v2 if p["v2_file"] == "genome" else rm
        got = tgt[p["v2_seq"]][p["v2_start"] - 1:p["v2_end"]]
        src = v1[p["v1_seq"]][p["v1_start"] - 1:p["v1_end"]]
        if p["status"] == "masked_adaptor":
            ok = set(got) == {"N"} and len(got) == len(src)
        else:
            ok = got == (src if p["rel"] == "+" else revcomp(src))
        if not ok:
            err.append(f"sequence mismatch {p['v1_seq']}:{p['v1_start']}-{p['v1_end']}")
    # v2-side: every base comes from a part; no terminal N; no adjacent gaps
    for o, s in v2.items():
        if len(s) != obj_len(lay.objs[o]):
            err.append(f"{o}: length mismatch")
        if s[:1] == "N" or s[-1:] == "N":
            err.append(f"{o}: terminal N")
    for o, s in rm.items():
        if s[:1] == "N" or s[-1:] == "N":
            err.append(f"{o}: terminal N in removed record")
    res["v1_bases"] = sum(len(v1[o]) for o in lay.v1_order)
    res["accounted_bases"] = sum(p["length"] for p in rows)
    res["by_kind_status"] = {f"{k}:{s}": n for (k, s), n in sorted(status.items())}
    res["pass"] = not err and res["v1_bases"] == res["accounted_bases"]
    return res


def gap_count(seqs):
    return sum(len(re.findall(r"N+", s)) for s in seqs.values())


def cmd_plan(a):
    final = read_tsv(a.final_actions)
    spec = read_tsv(a.move_spec)
    out = {}
    all_actions = []
    for hap in (1, 2):
        lengths = None
        if getattr(a, f"fai{hap}"):
            lengths = {}
            for line in open(getattr(a, f"fai{hap}")):
                f = line.split("\t")
                n = f[0][len(f"HAP{hap}_"):] if f[0].startswith(f"HAP{hap}_") else f[0]
                lengths[n] = int(f[1])
        rep = [dict(zip(["accession", "length", "action", "range", "name"], l.rstrip("\n").split("\t")))
               for l in open(getattr(a, f"adaptor{hap}")) if not l.startswith("#") and l.strip()]
        lay, acts = build_plan(
            hap, getattr(a, f"agp{hap}"), final, spec, read_tsv(getattr(a, f"orgseq{hap}")),
            read_tsv(getattr(a, f"orgseg{hap}")), rep,
            EXTRA_SEGMENTS[hap], EXTRA_DETACH[hap], lengths)
        rows = assign_v2(lay)
        out[hap] = dict(objs=lay.objs, removed=lay.removed, dropped=lay.dropped,
                        v1_order=lay.v1_order, new_names=list(lay.new_names), log=lay.log)
        all_actions += acts
    with open(a.out_json, "w") as fh:
        json.dump(out, fh)
    cols = ["hap", "unit", "action", "source", "lines", "target", "note"]
    with open(a.out_actions, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in all_actions:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(json.dumps({h: dict(v2_records=len(out[h]["objs"]), removed_records=len(out[h]["removed"]),
                              new_unplaced=len(out[h]["new_names"])) for h in out}))


def load_layout(path, hap):
    d = json.load(open(path))[str(hap)]
    lay = Layout.__new__(Layout)
    lay.hap = hap
    lay.objs = OrderedDict(d["objs"])
    lay.removed = OrderedDict(d["removed"])
    lay.dropped = d["dropped"]
    lay.v1_order = d["v1_order"]
    lay.new_names = OrderedDict((n, lay.objs[n][0]) for n in d["new_names"])
    lay.log = d["log"]
    return lay


def cmd_build(a):
    lay = load_layout(a.layout, a.hap)
    rows = assign_v2(lay)
    v1, _ = read_fasta(a.fasta, a.strip_prefix)
    missing = set(lay.v1_order) ^ set(v1)
    if missing:
        sys.exit(f"FASTA/AGP sequence sets differ: {sorted(missing)[:5]}")
    v2, rm = realise(lay, v1)
    res = validate(lay, rows, v1, v2, rm)
    order = v2_order(lay)
    with open(a.out_prefix + ".fa", "w") as fh:
        for o in order:
            write_fasta(fh, o, v2[o])
    with open(a.out_prefix + ".organelle_removed.fa", "w") as fh:
        for r, s in rm.items():
            write_fasta(fh, r, s)
    with open(a.out_prefix + ".agp", "w") as fh:
        fh.write("##agp-version\t2.1\n# PI494237 hap%d assembly v2; components are raw hifiasm contigs, "
                 "1-based inclusive raw coordinates\n" % a.hap)
        fh.write("\n".join(agp_lines(lay)) + "\n")
    with open(a.out_prefix + ".crosswalk.tsv", "w") as fh:
        fh.write("\t".join(CW_COLS) + "\n")
        for p in rows:
            fh.write("\t".join(str(p.get(c, "")) for c in CW_COLS) + "\n")
    with open(a.out_prefix + ".names.tsv", "w") as fh:
        fh.write("v2_name\tv1_seq\tv1_start\tv1_end\tv1_component\traw_contig\traw_beg\traw_end\tlength\treason\n")
        for n, p in lay.new_names.items():
            fh.write(f"{n}\t{p['v1_seq']}\t{p['v1_start']}\t{p['v1_end']}\t{p['v1_comp']}\t{p['comp']}\t"
                     f"{p['raw_beg']}\t{p['raw_end']}\t{p['length']}\t{p['note']}\n")
    chroms = [o for o in order if lay.is_chrom(o)]
    res.update(
        hap=a.hap,
        v1_records=len(v1), v2_records=len(v2), removed_records=len(rm),
        v1_chromosomes=sum(1 for o in v1 if o.startswith("Teff")), v2_chromosomes=len(chroms),
        v1_bp=sum(map(len, v1.values())), v2_bp=sum(map(len, v2.values())), removed_bp=sum(map(len, rm.values())),
        v1_gaps_chrom=gap_count({o: v1[o] for o in v1 if o.startswith("Teff")}),
        v2_gaps_chrom=gap_count({o: v2[o] for o in chroms}),
        v2_gaps_all=gap_count(v2),
        v2_agp_U_gaps=sum(1 for ps in lay.objs.values() for p in ps if p["kind"] == "N" and p["category"] != "masked_adaptor"),
        v2_masked_N_runs=sum(1 for ps in lay.objs.values() for p in ps if p["category"] == "masked_adaptor"),
        new_gaps=sum(1 for ps in lay.objs.values() for p in ps if p["category"] == "new_gap"),
        new_unplaced=len(lay.new_names),
        chrom_lengths={o: (len(v1[o]), len(v2[o])) for o in chroms},
        sha256={k: hashlib.sha256(open(a.out_prefix + k, "rb").read()).hexdigest()
                for k in (".fa", ".organelle_removed.fa", ".agp")},
        v2_seq_md5={o: hashlib.md5(v2[o].encode()).hexdigest() for o in order},
    )
    res["pass"] = res["pass"] and res["v2_chromosomes"] == 20
    json.dump(res, open(a.out_prefix + ".validation.json", "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("pass", "v1_bases", "accounted_bases", "v2_chromosomes",
                                          "v2_records", "removed_records", "v1_gaps_chrom", "v2_gaps_chrom")}))
    if not res["pass"]:
        print("\n".join(res["errors"][:20]), file=sys.stderr)
        sys.exit(1)


# ---------------------------------------------------------------------------------------- lift
def lift_line_cols(cols, index, prefix, start_i, end_i, strand_i, zero_based=False):
    seq = cols[0][len(prefix):] if prefix and cols[0].startswith(prefix) else cols[0]
    s, e = int(cols[start_i]), int(cols[end_i])
    if zero_based:
        s += 1
    r, why = map_interval(index, seq, s, e)
    if r is None:
        return None, why
    f, v2seq, ns, ne, rel = r
    out = list(cols)
    out[0] = (prefix if prefix and cols[0].startswith(prefix) else "") + v2seq
    out[start_i] = str(ns - 1 if zero_based else ns)
    out[end_i] = str(ne)
    if strand_i is not None and rel == "-" and out[strand_i] in "+-":
        out[strand_i] = "-" if out[strand_i] == "+" else "+"
    return (f, out), "ok"


GTF_GENE = re.compile(r'gene_id "([^"]+)"')


def gene_of(cols, fmt, parent):
    """Root gene id of a feature line (GFF3 via ID/Parent chain, GTF gene_id, BED name)."""
    if fmt == "bed":
        return cols[3] if len(cols) > 3 else f"{cols[0]}:{cols[1]}"
    if fmt == "gtf":
        m = GTF_GENE.search(cols[8])
        return m.group(1) if m else None
    at = gff_attrs(cols[8])
    x = at.get("ID") or at.get("Parent", "").split(",")[0]
    seen = set()
    while x in parent and x not in seen:
        seen.add(x)
        x = parent[x]
    return x


def lift_records(lines, index, fmt, prefix):
    """-> list of (line, gene, target_file|None, out_cols|reason). A gene is withheld as a whole
    ('gene_withheld') if any of its features cannot be lifted collinearly or lands on more than
    one v2 record (a model spanning a join that v2 breaks)."""
    parent = {}
    if fmt == "gff":
        for line in lines:
            if line.startswith("#") or not line.strip():
                continue
            at = gff_attrs(line.rstrip("\n").split("\t")[8])
            if "ID" in at and "Parent" in at:
                parent[at["ID"]] = at["Parent"].split(",")[0]
    recs, bad, seqs = [], {}, defaultdict(set)
    for line in lines:
        if line.startswith("#") or not line.strip():
            recs.append((line, None, "header", None))
            continue
        cols = line.rstrip("\n").split("\t")
        g = gene_of(cols, fmt, parent)
        if fmt == "bed":
            r, why = lift_line_cols(cols, index, prefix, 1, 2, 5 if len(cols) > 5 else None, True)
        else:
            r, why = lift_line_cols(cols, index, prefix, 3, 4, 6)
        if r is None:
            bad.setdefault(g, why)
            recs.append((line, g, None, why))
        else:
            seqs[g].add((r[0], r[1][0]))
            recs.append((line, g, r[0], r[1]))
    for g, s in seqs.items():
        if len(s) > 1:
            bad.setdefault(g, "split_records")
    return recs, bad


def cmd_lift(a):
    lay = load_layout(a.layout, a.hap)
    index = crosswalk_index(assign_v2(lay))
    with xopen(a.input) as fi:
        lines = fi.readlines()
    recs, bad = lift_records(lines, index, a.format, a.prefix)
    n = defaultdict(int)
    with open(a.out, "w") as fo, open(a.out_removed, "w") as fr, open(a.out_failed, "w") as ff:
        for line, g, f, out in recs:
            if f == "header":
                if not line.startswith("##sequence-region"):
                    fo.write(line)
                continue
            if g in bad:
                why = out if f is None else "gene_withheld"
                ff.write(f"{why}\t{bad[g]}\t{line}")
                n["withheld_lines"] += 1
                continue
            (fo if f == "genome" else fr).write("\t".join(out) + "\n")
            n[f] += 1
    n["withheld_genes"] = len(bad)
    print(json.dumps(dict(input=a.input, withheld=sorted(bad), **n)))


# --------------------------------------------------------------------------------------- genes
def gff_attrs(s):
    d = {}
    for kv in s.strip().strip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def read_genes_gff(paths):
    g = {}
    for path in paths:
        with xopen(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) > 8 and c[2] == "gene":
                    g[gff_attrs(c[8])["ID"]] = (c[0], int(c[3]), int(c[4]), c[6])
    return g


def locus_class(seq):
    m = re.match(r"^Teff\dH\d+([AB])$", seq)
    return f"chr{m.group(1)}" if m else ("organelle_removed" if seq.endswith("_organellar") or seq.startswith("rm")
                                          else "unplaced")


def cmd_genes(a):
    v1 = read_genes_gff([a.v1_gff])
    v2 = read_genes_gff([a.v2_gff])
    rm = read_genes_gff([a.removed_gff])
    removed_records = set()
    if a.removed_fai:
        removed_records = {l.split("\t")[0] for l in open(a.removed_fai)}
    cnt = defaultdict(int)
    with open(a.out, "w") as fh:
        fh.write("gene_id\tv1_seq\tv1_start\tv1_end\tv1_strand\tv2_file\tv2_seq\tv2_start\tv2_end\tv2_strand\t"
                 "change\tv1_class\tv2_class\tclass_change\n")
        for gid, (s, b, e, st) in v1.items():
            if gid in v2:
                f, (s2, b2, e2, st2) = "genome", v2[gid]
            elif gid in rm:
                f, (s2, b2, e2, st2) = "organelle_removed", rm[gid]
            else:
                f, s2, b2, e2, st2 = "withheld", "", "", "", ""
            if f == "withheld":
                ch = "withheld_split_model"
            elif f == "organelle_removed":
                ch = "removed_organellar"
            elif (s2, b2, e2, st2) == (s, b, e, st):
                ch = "unchanged"
            elif s2 == s and st2 == st:
                ch = "coord_shift"
            else:
                ch = "moved" + ("_seq" if s2 != s else "") + ("_strand" if st2 != st else "")
            c1 = locus_class(s)
            c2 = "organelle_removed" if f == "organelle_removed" or s2 in removed_records else \
                (locus_class(s2) if s2 else "withheld")
            cc = "" if c1 == c2 else f"{c1}->{c2}"
            cnt[ch] += 1
            if cc:
                cnt[cc] += 1
            fh.write(f"{gid}\t{s}\t{b}\t{e}\t{st}\t{f}\t{s2}\t{b2}\t{e2}\t{st2}\t{ch}\t{c1}\t{c2}\t{cc}\n")
    print(json.dumps(dict(sorted(cnt.items()))))


# ----------------------------------------------------------------------------------------- cds
CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, x in enumerate(_b):
    for j, y in enumerate(_b):
        for k, z in enumerate(_b):
            CODON[x + y + z] = _aa[16 * i + 4 * j + k]


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_cds_models(paths):
    """GFF3 CDS features -> transcript -> (seq, strand, [(start, end, phase)])."""
    m = defaultdict(list)
    for path in paths:
        with xopen(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) > 8 and c[2] == "CDS":
                    for par in gff_attrs(c[8])["Parent"].split(","):
                        m[par].append((c[0], c[6], int(c[3]), int(c[4]), c[7]))
    out = {}
    for t, fs in m.items():
        seqs, strands = {f[0] for f in fs}, {f[1] for f in fs}
        if len(seqs) != 1 or len(strands) != 1:
            out[t] = None
            continue
        out[t] = (fs[0][0], fs[0][1], sorted((f[2], f[3], f[4]) for f in fs))
    return out


def extract_cds(genome, model):
    seq, strand, exons = model
    s = "".join(genome[seq][b - 1:e] for b, e, _ in exons)
    if strand == "-":
        s = revcomp(s)
        first_phase = exons[-1][2]
    else:
        first_phase = exons[0][2]
    ph = int(first_phase) if first_phase in "012" else 0
    return s, ph


def cmd_cds(a):
    g1, _ = read_fasta(a.v1_fasta)
    g2, _ = read_fasta(a.v2_fasta)
    g2.update(read_fasta(a.removed_fasta)[0])
    m1 = read_cds_models([a.v1_gff])
    m2 = read_cds_models([a.v2_gff, a.removed_gff])
    withheld = set()
    if a.withheld:
        with open(a.withheld) as fh:
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if len(c) > 10 and c[4] == "CDS":
                    withheld.update(gff_attrs(c[10])["Parent"].split(","))
    res = dict(v1_transcripts=len(m1), v2_transcripts=len(m2), cds_identical=0, protein_identical=0,
               mismatch=[], missing=[], multi_seq=[], withheld_split_models=sorted(withheld))
    for t, mod in m1.items():
        if mod is None:
            res["multi_seq"].append(t)
            continue
        if t in withheld:
            continue
        if t not in m2 or m2[t] is None:
            res["missing"].append(t)
            continue
        c1, p1 = extract_cds(g1, mod)
        c2, p2 = extract_cds(g2, m2[t])
        if c1 == c2 and p1 == p2:
            res["cds_identical"] += 1
        else:
            res["mismatch"].append(t)
        if translate(c1[p1:]) == translate(c2[p2:]):
            res["protein_identical"] += 1
    res["pass"] = not res["mismatch"] and not res["missing"] and \
        res["cds_identical"] == len(m1) - len(res["multi_seq"]) - len(withheld)
    json.dump(res, open(a.out, "w"), indent=1)
    print(json.dumps({k: (len(v) if isinstance(v, list) else v) for k, v in res.items()}))
    if not res["pass"]:
        sys.exit(1)


# ------------------------------------------------------------------------------- AGP vs raw
def realise_agp(agp_path, raw):
    """Realise a v2 AGP (raw-contig components) -> {object: sequence}."""
    objs = OrderedDict()
    with open(agp_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            buf = objs.setdefault(f[0], [])
            if f[4] in ("N", "U"):
                buf.append("N" * int(f[5]))
            else:
                s = raw[f[5]][int(f[6]) - 1:int(f[7])]
                buf.append(s if f[8] == "+" else revcomp(s))
    return OrderedDict((k, "".join(v)) for k, v in objs.items())


def cmd_agpcheck(a):
    """Realise the v2 AGP from raw hifiasm contigs and compare per-object md5 to the build."""
    raw, _ = read_fasta(a.raw)
    seqs = realise_agp(a.agp, raw)
    exp = json.load(open(a.validation))["v2_seq_md5"]
    got = {k: hashlib.md5(v.encode()).hexdigest() for k, v in seqs.items()}
    bad = sorted(k for k in set(exp) | set(got) if exp.get(k) != got.get(k))
    print(json.dumps(dict(objects=len(got), expected=len(exp), mismatched=len(bad), first=bad[:5],
                          pass_=not bad)))
    if bad:
        sys.exit(1)


# ---------------------------------------------------------------------- project-specific config
# Terminal plastid segments flagged on control ends (archive_preflight organellar_segments seg_index)
EXTRA_SEGMENTS = {1: [("Teff1H6A", 0), ("Teff1H6A", 27)], 2: [("Teff2H10A", 17)]}
# Coordinator decision 2026-10-04 (B): detach the undetermined 14l 1-kb piece so the reordered
# 62l head is contiguous with the 2A core.
EXTRA_DETACH = {1: {"h1tg000014l_9507000_9507999":
                    "undetermined 1-kb piece; detached so the 62l head reorder restores 62l continuity "
                    "(coordinator decision 2026-10-04)"},
                2: {}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan")
    for h in (1, 2):
        p.add_argument(f"--agp{h}", required=True)
        p.add_argument(f"--orgseq{h}", required=True)
        p.add_argument(f"--orgseg{h}", required=True)
        p.add_argument(f"--adaptor{h}", required=True)
        p.add_argument(f"--fai{h}")
    p.add_argument("--final-actions", required=True)
    p.add_argument("--move-spec", required=True)
    p.add_argument("--out-json", required=True)
    p.add_argument("--out-actions", required=True)
    p.set_defaults(func=cmd_plan)
    p = sub.add_parser("build")
    p.add_argument("--layout", required=True)
    p.add_argument("--hap", type=int, required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--strip-prefix", default="")
    p.add_argument("--out-prefix", required=True)
    p.set_defaults(func=cmd_build)
    p = sub.add_parser("lift")
    p.add_argument("--layout", required=True)
    p.add_argument("--hap", type=int, required=True)
    p.add_argument("--input", required=True)
    p.add_argument("--format", choices=["gff", "gtf", "bed"], required=True)
    p.add_argument("--prefix", default="")
    p.add_argument("--out", required=True)
    p.add_argument("--out-removed", required=True)
    p.add_argument("--out-failed", required=True)
    p.set_defaults(func=cmd_lift)
    p = sub.add_parser("genes")
    p.add_argument("--v1-gff", required=True)
    p.add_argument("--v2-gff", required=True)
    p.add_argument("--removed-gff", required=True)
    p.add_argument("--removed-fai")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_genes)
    p = sub.add_parser("cds")
    for k in ("v1-fasta", "v1-gff", "v2-fasta", "v2-gff", "removed-fasta", "removed-gff", "out"):
        p.add_argument(f"--{k}", required=True)
    p.add_argument("--withheld", help="lift --out-failed file of the GFF3 (models withheld as split)")
    p.set_defaults(func=cmd_cds)
    p = sub.add_parser("agpcheck")
    p.add_argument("--agp", required=True)
    p.add_argument("--raw", required=True)
    p.add_argument("--validation", required=True)
    p.set_defaults(func=cmd_agpcheck)
    a = ap.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
