"""Site page: summary of ongoing work and results, slide-ready (source: docs/summary/summary.json)."""
import html
import json
from pathlib import Path

SRC = "docs/summary/summary.json"
TAG = {"done": ("done", "result"), "run": ("run", "in progress"), "todo": ("todo", "planned"), "check": ("todo", "to verify")}
ORDER = {"run": 0, "done": 1, "check": 2, "todo": 3}


def page_html(h, repo):
    page, block = h["page"], h["block"]
    d = json.loads((Path(repo) / SRC).read_text())
    areas = []
    for e in d["entries"]:
        if e["area"] not in areas:
            areas.append(e["area"])
    body = block("How to use this page", "<p>One card per study, newest results first within each area. The bullets are written to be "
                 "copied onto slides; every number traces to the frozen file listed under <i>sources</i>, and the linked page has the "
                 "full Question / Inputs / Method / Results / Assumptions / Reproduce blocks. Superseded statements are removed here and "
                 "kept in the review notes.</p>")
    for area in areas:
        cards = ""
        for e in sorted((x for x in d["entries"] if x["area"] == area), key=lambda x: (ORDER.get(x["status"], 9), x["title"])):
            cls, lab = TAG.get(e["status"], ("todo", e["status"]))
            bl = "".join(f"<li>{html.escape(b)}</li>" for b in e["bullets"])
            src = ", ".join(f"<code>{html.escape(s)}</code>" for s in e.get("sources", []))
            cards += (f'<div class="card"><h3>{html.escape(e["title"])}</h3><span class="tag {cls}">{lab}</span> '
                      f'<span class="upd">updated {e["updated"]}</span><ul>{bl}</ul>'
                      f'<p class="upd">sources: {src}</p>'
                     + (f'<a class="go" href="{e["page"]}">details &rarr;</a>' if e.get("page") else "") + "</div>")
        body += block(area, f'<div class="cards" style="grid-template-columns: 1fr">{cards}</div>')
    body += block("Decisions for the PI", "<ul>" + "".join(f"<li>{html.escape(x)}</li>" for x in d["decisions"]) + "</ul>")
    return page("summary.html", "Summary: ongoing work and results", body)
