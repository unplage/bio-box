"use strict";

const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const DIR = path.join(__dirname, "..");
const HTML_PATH = process.env.ANTIBODY_HTML || path.join(DIR, "index.html");
const html = fs.readFileSync(HTML_PATH, "utf8");
const manifest = JSON.parse(fs.readFileSync(path.join(DIR, "manifest.json"), "utf8"));
const sw = fs.readFileSync(path.join(DIR, "sw.js"), "utf8");
const icon = fs.readFileSync(path.join(DIR, "icon.svg"), "utf8");

let passed = 0;
let failed = 0;

function test(name, fn) {
  try {
    fn();
    passed++;
    console.log("ok   " + name);
  } catch (err) {
    failed++;
    console.log("FAIL " + name + "\n     " + err.message);
  }
}

function collect(re, text, group) {
  const out = [];
  let m;
  const g = re.global ? re : new RegExp(re.source, re.flags + "g");
  while ((m = g.exec(text)) !== null) out.push(m[group]);
  return out;
}

test("manifest: PWA 基本字段", () => {
  assert.strictEqual(manifest.start_url, "./index.html");
  assert.strictEqual(manifest.scope, "./");
  assert.strictEqual(manifest.lang, "zh-CN");
  assert.ok(manifest.name && manifest.short_name);
  assert.ok(Array.isArray(manifest.icons) && manifest.icons.length > 0);
  assert.ok(manifest.icons.some((i) => i.src === "icon.svg"));
  assert.ok(manifest.icons.some((i) => i.src === "icon-180.png" && i.sizes === "180x180"));
  assert.ok(manifest.icons.some((i) => i.src === "icon-192.png" && i.sizes === "192x192"));
  assert.ok(manifest.icons.some((i) => i.src === "icon-512.png" && i.sizes === "512x512"));
  assert.ok(manifest.icons.some((i) => i.src === "icon-maskable-192.png" && i.purpose === "maskable"));
  assert.ok(manifest.icons.some((i) => i.src === "icon-maskable-512.png" && i.purpose === "maskable"));
});

test("sw: 缓存前缀与核心资源", () => {
  assert.ok(sw.includes('CACHE_PREFIX = "antibody-engineering-"'));
  for (const asset of [
    '"./index.html"', '"./manifest.json"', '"./icon.svg"',
    '"./icon-180.png"', '"./icon-192.png"', '"./icon-512.png"',
    '"./icon-maskable-192.png"', '"./icon-maskable-512.png"', '"./favicon.ico"'
  ]) {
    assert.ok(sw.includes(asset), "缺少缓存资源 " + asset);
  }
  assert.ok(sw.includes("self.addEventListener(\"install\""));
  assert.ok(sw.includes("self.addEventListener(\"fetch\""));
});

test("icon: 有效 SVG", () => {
  assert.ok(icon.trim().startsWith("<svg"));
  assert.ok(icon.includes('viewBox="0 0 128 128"'));
});

test("icon: PNG 文件有效", () => {
  const files = [
    ["icon-180.png", 180], ["icon-192.png", 192], ["icon-512.png", 512],
    ["icon-maskable-192.png", 192], ["icon-maskable-512.png", 512]
  ];
  for (const [name, size] of files) {
    const buf = fs.readFileSync(path.join(DIR, name));
    assert.deepStrictEqual(Array.from(buf.subarray(0, 8)), [137, 80, 78, 71, 13, 10, 26, 10], name + " 不是 PNG");
    const w = buf.readUInt32BE(16);
    const h = buf.readUInt32BE(20);
    assert.strictEqual(w, size, name + " 宽度错误");
    assert.strictEqual(h, size, name + " 高度错误");
  }
  assert.ok(fs.existsSync(path.join(DIR, "favicon.ico")), "缺少 favicon.ico");
});

test("html: 关键章节 id 齐全", () => {
  const ids = new Set(collect(/id="([^"]+)"/g, html, 1));
  const required = [
    "basics", "numbering", "numbering-choice", "key-residues",
    "humanization", "hum-routes", "hum-phage", "hum-graft",
    "tool-wemol", "tool-biophi", "tool-local", "tool-compare", "hum-qc", "hum-toolchain",
    "maturation", "mat-virtual", "mat-phage", "mat-goldengate", "mat-primers",
    "mpnn", "thermompnn", "mpnn-antibody",
    "tools", "tools-external", "tools-choice",
    "glossary", "references"
  ];
  const missing = required.filter((id) => !ids.has(id));
  assert.deepStrictEqual(missing, [], "缺少章节: " + missing.join(", "));
});

test("html: 无重复 id", () => {
  const all = collect(/id="([^"]+)"/g, html, 1);
  const seen = new Set();
  const dup = [];
  for (const id of all) {
    if (seen.has(id)) dup.push(id);
    seen.add(id);
  }
  assert.deepStrictEqual(dup, [], "重复 id: " + dup.join(", "));
});

test("html: 所有 #anchor 均可解析", () => {
  const ids = new Set(collect(/id="([^"]+)"/g, html, 1));
  const anchors = collect(/href="#([^"]+)"/g, html, 1);
  const broken = anchors.filter((a) => !ids.has(a));
  assert.deepStrictEqual(broken, [], "断链锚点: " + broken.join(", "));
});

test("html: 相对链接均存在", () => {
  const rels = collect(/href="((?:\.\.?\/)[^"#?]+)"/g, html, 1);
  const missing = rels.filter((rel) => !fs.existsSync(path.resolve(DIR, rel)));
  assert.deepStrictEqual(missing, [], "缺失文件: " + missing.join(", "));
});

test("html: 无外部脚本 / 样式表 / CDN", () => {
  assert.ok(!/<script[^>]+src=/i.test(html), "存在外部 script src");
  assert.ok(!/<link[^>]+href="https?:/i.test(html), "存在外部样式/资源 link");
  assert.ok(!/cdn\./i.test(html), "包含 cdn. 引用");
});

test("html: 内联脚本语法有效", () => {
  const scripts = [];
  const re = /<script>([\s\S]*?)<\/script>/g;
  let m;
  while ((m = re.exec(html)) !== null) scripts.push(m[1]);
  assert.ok(scripts.length > 0, "未找到内联脚本");
  scripts.forEach((code, i) => {
    new vm.Script(code, { filename: "inline-" + i + ".js" });
  });
});

test("html: 注册 Service Worker", () => {
  assert.ok(html.includes('navigator.serviceWorker.register("sw.js")'));
});

test("html: 交互增强钩子齐备", () => {
  assert.ok(html.includes('rel="apple-touch-icon" href="icon-180.png"'));
  assert.ok(html.includes('id="tocSearch"'));
  assert.ok(html.includes('id="printRibbons"'));
  assert.ok(html.includes('id="printBtn"'));
  assert.ok(html.includes('id="case-4d5"'), "缺少 4D5 案例章节");
  for (const hook of ["renderPrintRibbons", "openLightbox", "filterToc", "beforeprint", "table-hint"]) {
    assert.ok(html.includes(hook), "缺少交互钩子 " + hook);
  }
});

test("html: 四套编号方案齐备", () => {
  for (const key of ["IMGT", "Kabat", "Chothia", "AbM"]) {
    assert.ok(new RegExp(key + "\\s*:\\s*\\{").test(html), "缺少编号方案 " + key);
  }
  assert.ok(html.includes('renderRibbon("IMGT")'));
});

test("html: 未泄露本地绝对路径 / 用户名", () => {
  assert.ok(!/\/home\/[^/\s]+/.test(html), "包含 Unix 用户目录绝对路径");
  assert.ok(!/\/Users\/[^/\s]+/.test(html), "包含 macOS 用户目录绝对路径");
  assert.ok(!/[A-Za-z]:\\\\Users\\\\/i.test(html), "包含 Windows 用户目录绝对路径");
});

test("html: 未残留编辑占位符", () => {
  assert.ok(!/<!--@PART|<!--@APPENDIX/.test(html), "残留占位符");
});

console.log("\n" + passed + " passed, " + failed + " failed");
if (failed > 0) process.exit(1);
