// Plays demo1 as a timedemo on the web build in a headless Chrome, and fails
// unless it plays all its frames without errors:
//   node .github/test-web.mjs directory [chrome]
// The directory is the build's, with index.html. Needs Node 22 or newer.
import { spawn } from "node:child_process";
import { mkdtempSync, readFileSync, rmSync } from "node:fs";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { join } from "node:path";

const FRAMES = 969; // in demo1, whatever the speed
const ARGS = ["+cl_startdemos", "0", "+timedemo", "demo1"];
const TYPES = { html: "text/html", js: "text/javascript",
	wasm: "application/wasm", data: "application/octet-stream" };

const [dir, chrome = "google-chrome"] = process.argv.slice(2);
if (!dir) {
	console.error("usage: test-web.mjs directory [chrome]");
	process.exit(2);
}

// the page as it is, but for the game's command line
const page = readFileSync(join(dir, "index.html"), "utf8");
const start = "var Module = {";
if (page.split(start).length != 2)
	throw new Error(`index.html has no single "${start}"`);
const args = `arguments: ${JSON.stringify(ARGS)},`;
const files = { "/": page.replace(start, `${start} ${args}`) };
for (const ext of ["js", "wasm", "data"])
	files[`/qrustyquake.${ext}`] =
		readFileSync(join(dir, `qrustyquake.${ext}`));
const server = createServer((req, res) => {
	const body = files[req.url];
	const type = TYPES[req.url == "/" ? "html" : req.url.split(".").pop()]
		|| "text/plain";
	res.writeHead(body ? 200 : 404, { "Content-Type": type });
	res.end(body);
});
await new Promise(done => server.listen(0, "127.0.0.1", done));

const profile = mkdtempSync(join(tmpdir(), "test-web-"));
const browser = spawn(chrome, ["--headless=new", "--mute-audio",
	"--no-first-run", "--window-size=1280,960",
	"--remote-debugging-port=0", `--user-data-dir=${profile}`,
	"about:blank"], { stdio: ["ignore", "ignore", "pipe"] });

let over = false;
function finish(error) {
	if (over)
		return;
	over = true;
	console.log(`test-web.mjs: ${error || "passed"}`);
	const leave = () => {
		rmSync(profile,
			{ recursive: true, force: true, maxRetries: 5 });
		process.exit(error ? 1 : 0);
	};
	if (browser.exitCode != null || browser.signalCode)
		leave(); // it's gone already
	browser.once("exit", leave);
	browser.kill();
}
browser.on("error", e => {
	console.log(`test-web.mjs: ${e.message}`);
	rmSync(profile, { recursive: true, force: true });
	process.exit(1);
});
browser.on("exit", () => finish("Chrome exited"));
setTimeout(() => finish("no end of the demo after 5 minutes"), 300000);

let log = "";
const endpoint = await new Promise(found => {
	browser.stderr.on("data", text => {
		log += text;
		const m = log.match(/DevTools listening on ws:\/\/([^/]+)/);
		if (m)
			found(m[1]);
	});
});
console.log("test-web.mjs: Chrome is up"); // both can take a while on CI
const tabs = await (await fetch(`http://${endpoint}/json/list`)).json();
const tab = tabs.find(t => t.type == "page");
const socket = new WebSocket(tab.webSocketDebuggerUrl);
let id = 0;
const send = (method, params = {}) =>
	socket.send(JSON.stringify({ id: ++id, method, params }));

socket.addEventListener("message", ({ data }) => {
	const { method, params } = JSON.parse(data);
	if (method == "Runtime.exceptionThrown") {
		const e = params.exceptionDetails;
		finish(`${e.text} ${e.exception?.description || ""}`);
	}
	if (method == "Page.loadEventFired")
		console.log("test-web.mjs: the page has loaded");
	if (method != "Runtime.consoleAPICalled")
		return;
	const line = params.args.map(a => a.value ?? a.description).join(" ");
	console.log(line);
	const frames = line.match(/^(\d+) frames .* fps/);
	if (frames)
		finish(frames[1] == FRAMES ? "" : `not ${FRAMES} frames`);
	else if (/Host_Error|^Error: |^Aborted/.test(line))
		finish("the game stopped, see above");
});
socket.addEventListener("open", () => {
	send("Runtime.enable");
	send("Page.enable");
	send("Page.navigate",
		{ url: `http://127.0.0.1:${server.address().port}/` });
});
