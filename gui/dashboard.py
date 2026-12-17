#!/usr/bin/env python3
"""Read-only web dashboard for qfit_pipeline runs.

Shows what status.sh, the stage logs and assess_results.sh already report, as
pages in a browser: one page per run (one row per structure) and one page per
structure. It never writes to a run directory and never starts a job.

Standard library only (Python 3.7+). Started by dashboard.sh, which documents
the options. Structure states come from `status.sh -t`, so the dashboard and
the command line always agree.
"""
import argparse
import html
import http.server
import os
import secrets
import socket
import subprocess
import sys
import threading
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAGES = ["pre_qfit", "qfit", "post_qfit"]
LOGS = STAGES + ["assess"]
STATES = ["complete", "flagged", "failed", "interrupted", "rejected", "running", "pending"]
NEEDS_ATTENTION = {"flagged", "failed", "interrupted"}
CACHE_SECONDS = 20
LOG_TAIL_LINES = 60
COOKIE = "qfit_dashboard"


# ______________________________ reading runs ______________________________

def is_run(path):
    return os.path.isfile(os.path.join(path, "run_info", "ids.txt"))


def find_runs(paths):
    """Run directories given directly, or one level below a given folder."""
    found = []
    for p in paths:
        p = os.path.abspath(p)
        if is_run(p):
            found.append(p)
        elif os.path.isdir(p):
            for name in sorted(os.listdir(p)):
                sub = os.path.join(p, name)
                if is_run(sub):
                    found.append(sub)
    runs, seen = {}, set()
    for path in found:
        if path in seen:
            continue
        seen.add(path)
        key = os.path.basename(path)
        if key in runs:  # same folder name under different parents
            key = os.path.basename(os.path.dirname(path)) + "-" + key
        n = 2
        base = key
        while key in runs:
            key = "%s-%d" % (base, n)
            n += 1
        runs[key] = path
    return runs


def read_text(path, limit=2_000_000):
    try:
        with open(path, errors="replace") as f:
            return f.read(limit)
    except OSError:
        return None


def tail(path, n):
    text = read_text(path, limit=50_000_000)
    if text is None:
        return None
    return "\n".join(text.splitlines()[-n:])


def key_values(path):
    out = {}
    for line in (read_text(path) or "").splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            out.setdefault(k.strip(), v.strip())
    return out


def read_tsv(path):
    text = read_text(path, limit=50_000_000)
    if not text:
        return [], []
    lines = text.splitlines()
    header = lines[0].split("\t")
    rows = [dict(zip(header, l.split("\t"))) for l in lines[1:] if l]
    return header, rows


class StatusCache:
    """status.sh -t per run, reused for CACHE_SECONDS (it takes a few seconds on large runs)."""

    def __init__(self):
        self.lock = threading.Lock()
        self.data = {}

    def get(self, run_dir, force=False):
        with self.lock:
            hit = self.data.get(run_dir)
        if hit and not force and time.time() - hit[0] < CACHE_SECONDS:
            return hit[1], hit[0]
        proc = subprocess.run(
            ["bash", os.path.join(REPO, "status.sh"), "-r", run_dir, "-t"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if proc.returncode != 0:
            raise RuntimeError(proc.stderr.strip() or "status.sh failed")
        lines = proc.stdout.splitlines()
        header = lines[0].split("\t") if lines else []
        rows = [dict(zip(header, l.split("\t"))) for l in lines[1:] if l]
        now = time.time()
        with self.lock:
            self.data[run_dir] = (now, rows)
        return rows, now


def attention(row):
    return row["state"] in NEEDS_ATTENTION or bool(row.get("qa_attention"))


def launches(run_dir):
    sub_root = os.path.join(run_dir, "run_info", "submissions")
    out = []
    for name in sorted(os.listdir(sub_root)) if os.path.isdir(sub_root) else []:
        d = os.path.join(sub_root, name)
        ids = read_text(os.path.join(d, "ids.txt")) or ""
        jobs = key_values(os.path.join(d, "jobs.txt"))
        commit = ""
        for line in (read_text(os.path.join(d, "versions.txt")) or "").splitlines():
            if line.startswith("pipeline commit:"):
                commit = line.split(":", 1)[1].strip()
            elif line.startswith("pipeline dirty:"):
                commit += " (" + line.split(":", 1)[1].strip() + ")"
        cancelled = read_text(os.path.join(d, "cancelled_tasks.txt")) or ""
        out.append({
            "name": name,
            "n": len([l for l in ids.splitlines() if l.strip()]),
            "jobs": ", ".join("%s %s" % (k, v) for k, v in jobs.items()),
            "dry": any(v.startswith("DRYRUN") for v in jobs.values()),
            "commit": commit,
            "cancelled": len([l for l in cancelled.splitlines() if l.strip()]),
        })
    return out


# ______________________________ HTML ______________________________

E = html.escape

CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,Helvetica,Arial,sans-serif;margin:0;color:#1f2328;background:#fafafa}
header{background:#24292f;color:#fff;padding:10px 20px;display:flex;gap:16px;align-items:baseline}
header a{color:#fff;text-decoration:none;font-weight:600}
header .crumbs a{font-weight:400;opacity:.85}
main{padding:16px 20px;max-width:1500px}
h1{font-size:1.3em;margin:.2em 0 .6em} h2{font-size:1.05em;margin:1.4em 0 .5em}
table{border-collapse:collapse;background:#fff;font-size:13px}
th,td{border:1px solid #d0d7de;padding:4px 8px;text-align:left;vertical-align:top}
th{background:#f3f4f6;position:sticky;top:0;cursor:pointer;white-space:nowrap}
td.num{text-align:right;font-variant-numeric:tabular-nums}
.st{display:inline-block;padding:1px 7px;border-radius:9px;font-size:12px;font-weight:600;color:#fff}
.complete{background:#1a7f37}.flagged{background:#bf8700}.failed{background:#cf222e}
.interrupted{background:#bc4c00}.rejected{background:#6e7781}.running{background:#0969da}.pending{background:#8c959f}
.done{background:#1a7f37}
.bar{display:flex;gap:6px;flex-wrap:wrap;align-items:center;margin:8px 0}
.bar button{border:1px solid #d0d7de;background:#fff;border-radius:6px;padding:3px 10px;cursor:pointer;font-size:13px}
.bar button.on{background:#24292f;color:#fff;border-color:#24292f}
.bar input{padding:4px 8px;border:1px solid #d0d7de;border-radius:6px}
.muted{color:#656d76;font-size:12px}
.warn{color:#cf222e}
pre{background:#fff;border:1px solid #d0d7de;padding:8px;overflow:auto;max-height:500px;font-size:12px}
code{font-size:12px}
.copy{font-size:11px;padding:0 6px;margin-left:6px;cursor:pointer}
details{margin:6px 0} summary{cursor:pointer}
.kv td:first-child{color:#656d76}
"""

JS = """
function sortTable(th){
  const t=th.closest('table'), i=[...th.parentNode.children].indexOf(th), b=t.tBodies[0];
  const asc=th.dataset.asc!=='1'; th.dataset.asc=asc?'1':'0';
  const v=r=>{const c=r.children[i]; const s=(c.dataset.v!==undefined?c.dataset.v:c.innerText).trim();
    const n=parseFloat(s); return s!==''&&!isNaN(n)&&/^[-+]?[0-9.]+$/.test(s)?n:s.toLowerCase();};
  [...b.rows].sort((x,y)=>{const a=v(x),c=v(y); if(a===c)return 0;
    if(typeof a!==typeof c)return (typeof a==='number')===asc?-1:1; return (a<c)===asc?-1:1;})
    .forEach(r=>b.appendChild(r));
}
let filt='all';
function setFilter(f,btn){filt=f;document.querySelectorAll('.bar button').forEach(b=>b.classList.remove('on'));btn.classList.add('on');apply();}
function apply(){
  const q=(document.getElementById('q')||{value:''}).value.trim().toUpperCase(); let n=0;
  document.querySelectorAll('tr[data-state]').forEach(r=>{
    const ok=(filt==='all'||r.dataset.state===filt||(filt==='attention'&&r.dataset.att==='1'))&&(!q||r.dataset.id.includes(q));
    r.style.display=ok?'':'none'; if(ok)n++;});
  const s=document.getElementById('shown'); if(s)s.textContent=n;
}
function copyText(t,b){navigator.clipboard.writeText(t).then(()=>{const o=b.textContent;b.textContent='copied';setTimeout(()=>b.textContent=o,1200);});}
document.querySelectorAll('th').forEach(th=>th.addEventListener('click',()=>sortTable(th)));
"""


def page(title, body, crumbs=()):
    trail = " / ".join('<a href="%s">%s</a>' % (E(h), E(t)) for h, t in crumbs)
    return ("<!DOCTYPE html><html><head><meta charset='utf-8'><title>%s</title>"
            "<style>%s</style></head><body><header><a href='/'>qFit pipeline</a>"
            "<span class='crumbs'>%s</span></header><main>%s</main><script>%s</script></body></html>"
            % (E(title), CSS, trail, body, JS))


def badge(state):
    return '<span class="st %s">%s</span>' % (E(state), E(state))


def copy_button(text):
    return '<button class="copy" onclick="copyText(%s,this)">copy</button>' % E(repr(text))


def ago(t):
    s = int(time.time() - t)
    return "just now" if s < 2 else "%d s ago" % s


def table(header, rows, cls=""):
    out = ["<table class='%s'><thead><tr>" % cls]
    out += ["<th>%s</th>" % E(h) for h in header]
    out.append("</tr></thead><tbody>")
    for r in rows:
        out.append("<tr>" + "".join("<td>%s</td>" % E(r.get(h, "")) for h in header) + "</tr>")
    out.append("</tbody></table>")
    return "".join(out)


# ______________________________ pages ______________________________

class Dashboard:
    def __init__(self, paths):
        self.paths = paths
        self.cache = StatusCache()

    def runs(self):
        return find_runs(self.paths)  # rescanned each time, so new runs appear

    def page_runs(self, force):
        runs = self.runs()
        if not runs:
            return page("Runs", "<h1>Runs</h1><p>No run directories found under: %s</p>"
                        % E(", ".join(self.paths)))

        def one(item):
            key, path = item
            try:
                rows, t = self.cache.get(path, force)
                return key, path, rows, t, None
            except Exception as e:  # noqa: BLE001 - show the error on the page
                return key, path, [], 0, str(e)

        with ThreadPoolExecutor(max_workers=8) as pool:
            results = list(pool.map(one, sorted(runs.items())))
        body = ["<h1>Runs</h1><div class='bar'><a href='/?refresh=1'><button>Refresh</button></a>"
                "<span class='muted'>Read-only. States as reported by <code>status.sh</code>.</span></div>",
                "<table><thead><tr><th>run</th><th>structures</th>"]
        body += ["<th>%s</th>" % s for s in STATES]
        body.append("<th>need attention</th><th>last launch</th><th>folder</th></tr></thead><tbody>")
        for key, path, rows, t, err in results:
            counts = {s: 0 for s in STATES}
            for r in rows:
                counts[r["state"]] = counts.get(r["state"], 0) + 1
            subs = launches(path)
            last = subs[-1]["name"] if subs else ""
            body.append("<tr><td><a href='/run/%s'>%s</a></td><td class='num'>%d</td>"
                        % (urllib.parse.quote(key), E(key), len(rows)))
            body += ["<td class='num'>%s</td>" % (counts[s] or "") for s in STATES]
            att = sum(attention(r) for r in rows)
            body.append("<td class='num'>%s</td><td>%s</td><td><code>%s</code>%s</td></tr>"
                        % (att or "", E(last), E(path),
                           (" <span class='warn'>%s</span>" % E(err)) if err else ""))
        body.append("</tbody></table>")
        return page("Runs", "".join(body))

    def page_run(self, key, force):
        path = self.runs()[key]
        rows, t = self.cache.get(path, force)
        counts = {}
        for r in rows:
            counts[r["state"]] = counts.get(r["state"], 0) + 1
        n_att = sum(attention(r) for r in rows)
        q = urllib.parse.quote(key)
        b = ["<h1>%s</h1><div class='muted'><code>%s</code> %s &middot; status from %s "
             "&middot; <a href='/run/%s?refresh=1'>refresh</a></div>"
             % (E(key), E(path), copy_button(path), ago(t), q)]
        b.append("<div class='bar'><button class='on' onclick=\"setFilter('all',this)\">all %d</button>"
                 "<button onclick=\"setFilter('attention',this)\">needs attention %d</button>"
                 % (len(rows), n_att))
        for s in STATES:
            if counts.get(s):
                b.append("<button onclick=\"setFilter('%s',this)\">%s %d</button>" % (s, s, counts[s]))
        b.append("<input id='q' placeholder='search ID' oninput='apply()'>"
                 "<span class='muted'><span id='shown'>%d</span> shown</span></div>" % len(rows))
        b.append("<p class='muted'>Needs attention: failed, interrupted or flagged (final R-free "
                 "rose past the limit), or assess_results.sh found a structure-level problem. "
                 "Click a column header to sort, an ID for details.</p>")
        b.append("<table><thead><tr><th>ID</th><th>state</th><th>stage</th><th>R-free pre-qFit</th>"
                 "<th>final</th><th>change</th><th>input fixes</th><th>QA flagged residues</th>"
                 "<th>QA attention</th><th>reason</th></tr></thead><tbody>")
        for r in rows:
            b.append(
                "<tr data-state='%s' data-att='%d' data-id='%s'><td><a href='/run/%s/s/%s'>%s</a></td>"
                "<td data-v='%s'>%s</td><td>%s</td><td class='num'>%s</td><td class='num'>%s</td>"
                "<td class='num'>%s</td><td>%s</td><td class='num'>%s</td><td>%s</td><td>%s</td></tr>"
                % (E(r["state"]), attention(r), E(r["id"].upper()), q, urllib.parse.quote(r["id"]),
                   E(r["id"]), E(r["state"]), badge(r["state"]),
                   E("" if r["stage"] == "-" else r["stage"]), E(r["pre_rfree"]),
                   E(r["final_rfree"]), E(r["rfree_change"]), E(r["fixes"].replace(",", ", ")),
                   E(r["qa_flagged"]), E(r["qa_attention"]), E(r["reason"])))
        b.append("</tbody></table>")

        subs = launches(path)
        b.append("<h2>Launches</h2>")
        if subs:
            b.append("<table><thead><tr><th>launch</th><th>structures</th><th>jobs</th>"
                     "<th>taken over</th><th>pipeline commit</th></tr></thead><tbody>")
            for s in reversed(subs):
                b.append("<tr><td>%s%s</td><td class='num'>%d</td><td>%s</td><td class='num'>%s</td>"
                         "<td>%s</td></tr>"
                         % (E(s["name"]), " <span class='muted'>(dry run)</span>" if s["dry"] else "",
                            s["n"], E(s["jobs"]), s["cancelled"] or "", E(s["commit"])))
            b.append("</tbody></table>")
        else:
            b.append("<p class='muted'>None recorded.</p>")
        cfg = read_text(os.path.join(path, "run_info", "config.sh"))
        if cfg is not None:
            b.append("<details><summary>Run config (<code>run_info/config.sh</code>)</summary><pre>%s</pre>"
                     "</details>" % E(cfg))
        return page(key, "".join(b), [("/run/" + q, key)])

    def page_structure(self, key, sid, force):
        run_dir = self.runs()[key]
        rows, t = self.cache.get(run_dir, force)
        row = next((r for r in rows if r["id"] == sid), None)
        if row is None:
            raise KeyError(sid)
        d = os.path.join(run_dir, "structures", sid)
        lid = sid.lower()
        q, qs = urllib.parse.quote(key), urllib.parse.quote(sid)
        b = ["<h1>%s %s</h1><div class='muted'><code>%s</code> %s &middot; status from %s "
             "&middot; <a href='/run/%s/s/%s?refresh=1'>refresh</a></div>"
             % (E(sid), badge(row["state"]), E(d), copy_button(d), ago(t), q, qs)]
        if row["reason"]:
            b.append("<p><b>%s%s:</b> %s</p>" % (E(row["state"]),
                     (" at " + E(row["stage"])) if row["stage"] != "-" else "", E(row["reason"])))

        # Stages
        b.append("<h2>Stages</h2><table><thead><tr><th>stage</th><th>state</th><th>finished / started</th>"
                 "<th>run time</th><th>job</th><th>host</th><th>log</th></tr></thead><tbody>")
        for s in STAGES:
            st, m = "pending", {}
            for kind in ("done", "rejected", "running", "failed"):
                f = os.path.join(d, "status", "%s.%s" % (s, kind))
                if os.path.isfile(f):
                    st, m = kind, key_values(f)
                    break
            if st == "running" and row["stage"] == s:
                st = row["state"]  # running or interrupted, as status.sh decided
            secs = m.get("seconds", "")
            dur = ("%d min" % round(int(secs) / 60)) if secs.isdigit() else ""
            log = os.path.join(d, "logs", s + ".log")
            b.append("<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>"
                     % (s, badge(st), E(m.get("time", m.get("start", ""))), dur, E(m.get("job", "")),
                        E(m.get("host", "")),
                        "<a href='/run/%s/s/%s/log/%s'>full log</a>" % (q, qs, s) if os.path.isfile(log) else ""))
        b.append("</tbody></table>")

        # Log tails: the stage that stopped first, open
        for s in LOGS:
            log = os.path.join(d, "logs", s + ".log")
            text = tail(log, LOG_TAIL_LINES)
            if text is None:
                continue
            open_ = " open" if s == row["stage"] and row["state"] != "pending" else ""
            b.append("<details%s><summary>%s log, last %d lines <a href='/run/%s/s/%s/log/%s'>(full)</a>"
                     "</summary><pre>%s</pre></details>" % (open_, s, LOG_TAIL_LINES, q, qs, s, E(text)))

        # R-free
        rf = os.path.join(d, lid + "_rfree.txt")
        if os.path.isfile(rf):
            v = key_values(rf)
            b.append("<h2>R-free</h2><table class='kv'><tbody>"
                     "<tr><td>pre-qFit refinement</td><td>%s</td></tr><tr><td>final</td><td>%s</td></tr>"
                     "<tr><td>change</td><td>%s (limit +%s)</td></tr><tr><td>verdict</td><td>%s</td></tr>"
                     "</tbody></table>" % tuple(E(v.get(k, "")) for k in
                                                ("pre_rfree", "final_rfree", "change", "limit", "verdict")))

        # Input fixes
        fx = os.path.join(d, lid + "_fixes.txt")
        if os.path.isfile(fx):
            fixes = [l.split("\t", 1) + [""] for l in (read_text(fx) or "").splitlines() if l]
            b.append("<h2>Input fixes</h2><table><thead><tr><th>fix</th><th>detail</th></tr></thead><tbody>")
            b += ["<tr><td>%s</td><td>%s</td></tr>" % (E(f[0]), E(f[1])) for f in fixes]
            b.append("</tbody></table>")

        # Assessment
        qa_txt = os.path.join(d, lid + "_assessment.txt")
        qa_tsv = os.path.join(d, lid + "_assessment.tsv")
        b.append("<h2>Assessment</h2>")
        if os.path.isfile(qa_txt):
            v = key_values(qa_txt)
            if v.get("attention"):
                b.append("<p class='warn'><b>Attention:</b> %s</p>" % E(v["attention"]))
            keys = ["residues", "flagged_residues", "worse_than_input", "occupancy_sum",
                    "multiconf_residues", "distinct_multiconf_residues", "mean_conformers",
                    "max_conformers", "duplicate_residues", "worse_in_place", "weak_before_qfit",
                    "rebuilt_from_truncated", "weak_alt_density", "negative_difference",
                    "resolution", "density_checked", "compared_with_input"]
            b.append("<table class='kv'><tbody>%s</tbody></table>" % "".join(
                "<tr><td>%s</td><td>%s</td></tr>" % (E(k), E(v[k])) for k in keys if k in v))
            header, res = read_tsv(qa_tsv)
            flagged = [r for r in res if r.get("issues")]
            noted = [r for r in res if r.get("notes") and not r.get("issues")]
            cols = ["chain", "residue", "resname", "issues", "reason"]
            b.append("<h2>Flagged residues (%d)</h2>" % len(flagged))
            b.append(table(cols, flagged) if flagged else "<p class='muted'>None.</p>")
            if noted:
                b.append("<details><summary>Residues with notes only (%d)</summary>%s</details>"
                         % (len(noted), table(["chain", "residue", "resname", "notes"], noted)))
            if res:
                b.append("<details><summary>All residues (%d)</summary>%s</details>" % (len(res), table(header, res)))
        else:
            b.append("<p class='muted'>Not assessed yet (run <code>assess_results.sh</code>).</p>")

        # Key files
        files = [("input model", lid + ".pdb"), ("input data", lid + ".mtz"),
                 ("pre-qFit refined model", lid + ".updated_refine_001.pdb"),
                 ("pre-qFit refined data", lid + ".updated_refine_001.mtz"),
                 ("composite omit map", "composite_omit_map.mtz"),
                 ("qFit model", "multiconformer_model2.pdb"),
                 ("final model", lid + "_qFit.pdb"), ("final map coefficients", lid + "_qFit.mtz"),
                 ("deposited model", lid + ".original.pdb"), ("deposited data", lid + ".original.mtz")]
        have = [(label, os.path.join(d, f)) for label, f in files if os.path.isfile(os.path.join(d, f))]
        if have:
            b.append("<h2>Files</h2><p class='muted'>Open these in Coot, ChimeraX or PyMOL.</p>"
                     "<table class='kv'><tbody>")
            b += ["<tr><td>%s</td><td><code>%s</code>%s</td></tr>" % (E(l), E(p), copy_button(p)) for l, p in have]
            b.append("</tbody></table>")
        return page(sid, "".join(b), [("/run/" + q, key), ("/run/%s/s/%s" % (q, qs), sid)])

    def log_text(self, key, sid, stage):
        run_dir = self.runs()[key]
        ids = (read_text(os.path.join(run_dir, "run_info", "ids.txt")) or "").split()
        if sid not in ids or stage not in LOGS:
            raise KeyError(sid)
        text = read_text(os.path.join(run_dir, "structures", sid, "logs", stage + ".log"), limit=50_000_000)
        if text is None:
            raise KeyError(stage)
        return text


# ______________________________ server ______________________________

def make_handler(dash, token):
    class Handler(http.server.BaseHTTPRequestHandler):
        server_version = "qfit-dashboard"

        def log_message(self, fmt, *args):  # quiet
            pass

        def send(self, code, body, ctype="text/html; charset=utf-8", headers=()):
            data = body.encode("utf-8", "replace")
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            for k, v in headers:
                self.send_header(k, v)
            self.end_headers()
            self.wfile.write(data)

        def authorized(self, query):
            cookies = {}
            for part in self.headers.get("Cookie", "").split(";"):
                if "=" in part:
                    k, v = part.strip().split("=", 1)
                    cookies[k] = v
            if secrets.compare_digest(cookies.get(COOKIE, ""), token):
                return "ok"
            if secrets.compare_digest(query.get("token", [""])[0], token):
                return "login"
            return None

        def do_GET(self):
            url = urllib.parse.urlsplit(self.path)
            query = urllib.parse.parse_qs(url.query)
            auth = self.authorized(query)
            if auth is None:
                return self.send(403, page("Forbidden", "<h1>Forbidden</h1><p>Open the link with the "
                                           "token that dashboard.sh printed.</p>"))
            if auth == "login":  # set the cookie and drop the token from the address bar
                rest = [(k, v) for k, vs in query.items() if k != "token" for v in vs]
                loc = url.path + ("?" + urllib.parse.urlencode(rest) if rest else "")
                return self.send(303, "", headers=[
                    ("Location", loc),
                    ("Set-Cookie", "%s=%s; HttpOnly; SameSite=Strict; Path=/" % (COOKIE, token))])
            force = "refresh" in query
            parts = [urllib.parse.unquote(p) for p in url.path.split("/") if p]
            try:
                if not parts:
                    return self.send(200, dash.page_runs(force))
                if parts[0] == "run" and len(parts) == 2:
                    return self.send(200, dash.page_run(parts[1], force))
                if parts[0] == "run" and len(parts) == 4 and parts[2] == "s":
                    return self.send(200, dash.page_structure(parts[1], parts[3], force))
                if parts[0] == "run" and len(parts) == 6 and parts[2] == "s" and parts[4] == "log":
                    return self.send(200, dash.log_text(parts[1], parts[3], parts[5]),
                                     ctype="text/plain; charset=utf-8")
            except KeyError:
                pass
            except Exception as e:  # noqa: BLE001
                return self.send(500, page("Error", "<h1>Error</h1><pre>%s</pre>" % E(str(e))))
            return self.send(404, page("Not found", "<h1>Not found</h1><p><a href='/'>All runs</a></p>"))

        def do_POST(self):
            self.send(405, "read-only", ctype="text/plain")

        do_PUT = do_DELETE = do_PATCH = do_POST

    return Handler


def free_port(start):
    for port in range(start, start + 200):
        with socket.socket() as s:
            try:
                s.bind(("127.0.0.1", port))
                return port
            except OSError:
                continue
    sys.exit("No free port found from %d to %d." % (start, start + 199))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="+", help="run directories, or folders containing run directories")
    ap.add_argument("-p", "--port", type=int, default=0, help="port (default: first free from 8700)")
    args = ap.parse_args()
    dash = Dashboard([os.path.abspath(p) for p in args.paths])
    runs = dash.runs()
    if not runs:
        sys.exit("No run directories (with run_info/ids.txt) found in: %s" % " ".join(args.paths))
    port = args.port or free_port(8700)
    token = secrets.token_urlsafe(24)
    server = http.server.ThreadingHTTPServer(("127.0.0.1", port), make_handler(dash, token))
    user = os.environ.get("USER", "you")
    host = socket.getfqdn()
    print("qFit pipeline dashboard (read-only): %d run%s" % (len(runs), "" if len(runs) == 1 else "s"))
    print()
    print("  Open:  http://localhost:%d/?token=%s" % (port, token))
    print()
    print("If this is a remote machine (e.g. a cluster login node), first run on your own computer:")
    print("  ssh -N -L %d:localhost:%d %s@%s" % (port, port, user, host))
    print("then open the link above there. Keep the link private: it gives access to the dashboard.")
    print("Ctrl-C stops the dashboard.")
    sys.stdout.flush()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")


if __name__ == "__main__":
    main()
