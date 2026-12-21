"""C++ rebuild-from-spec agent on DeepSeek via OpenRouter: one model, a few file tools, a spend cap.

usage: python3 agent_loop.py <workdir> <brief.md> <log.jsonl> [cap_usd]
The model can only read/write its own three files and run them; it never sees the original code.
"""
import json, os, subprocess, sys, time, urllib.request, urllib.error

WORK, BRIEF, LOG = sys.argv[1], sys.argv[2], sys.argv[3]
CAP = float(sys.argv[4]) if len(sys.argv) > 4 else 2.0
MODEL = "deepseek/deepseek-v4.1-flash"
MAX_TURNS = 80
FILES = ["rebuilt.cpp", "assumptions.md", "sanity_check.cpp"]
READONLY = ["rebuilt.hpp"]
KEY = os.environ["OPENROUTER_API_KEY"]  # an OpenRouter key

def tool(name, desc, props, req):
    return {"type": "function", "function": {"name": name, "description": desc,
            "parameters": {"type": "object", "properties": props, "required": req}}}
PATH = {"type": "string", "enum": FILES}
TOOLS = [
    tool("write_file", "Write a whole file (replaces it).", {"path": PATH, "content": {"type": "string"}}, ["path", "content"]),
    tool("edit_file", "Replace one exact, unique piece of text in a file.",
         {"path": PATH, "old_text": {"type": "string"}, "new_text": {"type": "string"}}, ["path", "old_text", "new_text"]),
    tool("read_file", "Read one of your files, or the given interface rebuilt.hpp.", {"path": {"type": "string", "enum": FILES + READONLY}}, ["path"]),
    tool("build_and_run", "Compile rebuilt.cpp + sanity_check.cpp with clang++ -std=c++20 -O2 and run the result. Returns the compiler errors or the program's output.", {}, []),
    tool("finish", "Call when the three files are written and the sanity check compiles and passes.", {"summary": {"type": "string"}}, ["summary"]),
]

def run_tool(name, a):
    p = os.path.join(WORK, a.get("path", "")) if a.get("path") in FILES else None
    if name == "write_file":
        open(p, "w").write(a["content"]); return f"wrote {a['path']} ({len(a['content'].splitlines())} lines)"
    if name == "edit_file":
        s = open(p).read() if os.path.exists(p) else ""
        n = s.count(a["old_text"])
        if n != 1: return f"refused: old_text occurs {n} times in {a['path']}"
        open(p, "w").write(s.replace(a["old_text"], a["new_text"])); return "edited"
    if name == "read_file":
        q = os.path.join(WORK, a.get("path", "")) if a.get("path") in FILES + READONLY else None
        return open(q).read() if q and os.path.exists(q) else "no such file yet"
    if name == "build_and_run":
        try:
            c = subprocess.run(["clang++", "-std=c++20", "-O2", "-I.", "rebuilt.cpp", "sanity_check.cpp", "-o", "sanity"], cwd=WORK, capture_output=True, text=True, timeout=300)
            if c.returncode: return "compile failed\n" + (c.stdout + c.stderr)[-8000:]
            r = subprocess.run(["./sanity"], cwd=WORK, capture_output=True, text=True, timeout=180)
            out = r.stdout + r.stderr
            return f"compiled; program exit {r.returncode}\n" + (out[-8000:] if len(out) > 8000 else out)
        except subprocess.TimeoutExpired:
            return "timed out"
    return "unknown tool"

def call(messages):
    body = json.dumps({"model": MODEL, "messages": messages, "tools": TOOLS, "max_tokens": 65536,
                       "usage": {"include": True}}).encode()
    for attempt in range(4):
        req = urllib.request.Request("https://openrouter.ai/api/v1/chat/completions", body,
                                     {"Authorization": "Bearer " + KEY, "Content-Type": "application/json"})
        try:
            with urllib.request.urlopen(req, timeout=1200) as r:
                d = json.load(r)
            if "choices" in d: return d
            err = d
        except urllib.error.HTTPError as e:
            err = {"http": e.code, "body": e.read()[:500].decode("utf-8", "replace")}
        except Exception as e:
            err = {"exc": repr(e)[:300]}
        log({"retry": attempt, "error": err}); time.sleep(10 * (attempt + 1))
    raise SystemExit("model call failed 4 times")

def log(x):
    with open(LOG, "a") as f: f.write(json.dumps(x) + "\n")

messages = [{"role": "user", "content": open(BRIEF).read()}]
spent, idle = 0.0, 0
for turn in range(1, MAX_TURNS + 1):
    d = call(messages)
    u = d.get("usage", {}); spent += float(u.get("cost") or 0)
    m = d["choices"][0]["message"]
    keep = {"role": "assistant", "content": m.get("content") or ""}
    if m.get("tool_calls"): keep["tool_calls"] = m["tool_calls"]
    if m.get("reasoning_details"): keep["reasoning_details"] = m["reasoning_details"]
    messages.append(keep)
    calls = m.get("tool_calls") or []
    log({"turn": turn, "spent": round(spent, 4), "usage": {k: u.get(k) for k in ("prompt_tokens", "completion_tokens", "cost")},
         "finish": d["choices"][0].get("finish_reason"), "text": (m.get("content") or "")[:400],
         "tools": [(c["function"]["name"], c["function"].get("arguments", "")[:120]) for c in calls]})
    print(f"turn {turn}: ${spent:.3f}, tools {[c['function']['name'] for c in calls]}", flush=True)
    done = False
    for c in calls:
        try: a = json.loads(c["function"].get("arguments") or "{}")
        except json.JSONDecodeError as e: res = f"refused: arguments are not valid JSON ({e})"
        else:
            if c["function"]["name"] == "finish":
                missing = [f for f in FILES if not os.path.exists(os.path.join(WORK, f))]
                res = f"refused: missing {missing}" if missing else "finished"; done = not missing
            else: res = run_tool(c["function"]["name"], a)
        messages.append({"role": "tool", "tool_call_id": c["id"], "content": res})
    if done: print("FINISHED", f"${spent:.3f}"); log({"end": "finished", "spent": spent}); break
    if not calls:
        idle += 1
        if idle >= 3: print("STOPPED: no tool calls"); log({"end": "idle", "spent": spent}); break
        messages.append({"role": "user", "content": "Continue with the tools. Call finish when the three files are written and the sanity check compiles and passes."})
    else: idle = 0
    if spent >= CAP: print("STOPPED: cap", f"${spent:.3f}"); log({"end": "cap", "spent": spent}); break
else:
    print("STOPPED: turn limit"); log({"end": "turns", "spent": spent})
