"use strict";
/*
 * protein-analyse 零依赖回归测试（Node，无 npm 依赖）
 *   node tools/protein-analyse/tests/run.js          跑全部用例
 *   node tools/protein-analyse/tests/run.js fasta    只跑名字含 "fasta" 的用例
 *   PROTEIN_ANALYSE_HTML=<path> 指定被测 index.html
 *
 * 覆盖重点：批量 FASTA 解析（按 > 标题行区分序列）与批量 pI / MW 计算，
 * 并断言批量结果与单条计算路径逐位一致；简并序列覆盖严格子立方体压缩、
 * 额外组合拒绝、AA 反向翻译与导出/渲染。
 */
const fs = require("fs");
const path = require("path");

const HTML_PATH = process.env.PROTEIN_ANALYSE_HTML || path.join(__dirname, "..", "index.html");

/* ── 最小 DOM 桩：让 index.html 内联脚本能在 Node 中加载 ── */
function makeStubEl(id) {
    return {
        id: id,
        value: "",
        checked: false,
        textContent: "",
        innerHTML: "",
        className: "",
        style: {},
        dataset: {},
        files: [],
        classList: { add() {}, remove() {}, toggle() {}, contains() { return false; } },
        addEventListener() {}, removeEventListener() {},
        appendChild() {}, removeChild() {}, insertBefore() {}, replaceChild() {},
        click() {}, focus() {}, blur() {}, scrollIntoView() {},
        querySelector() { return null; }, querySelectorAll() { return []; },
        getAttribute() { return null; }, setAttribute() {}, removeAttribute() {}
    };
}

function loadApi() {
    const html = fs.readFileSync(HTML_PATH, "utf8");
    const m = html.match(/<script>([\s\S]*?)<\/script>/);
    if (!m) throw new Error("未在 " + HTML_PATH + " 中找到内联 <script>");
    const cache = new Map();
    const document = {
        getElementById(id) {
            if (!cache.has(id)) cache.set(id, makeStubEl(id));
            return cache.get(id);
        },
        querySelector(sel) { return makeStubEl(sel); },
        querySelectorAll() { return []; },
        createElement() { return makeStubEl("created"); },
        createElementNS() { return makeStubEl("created"); },
        body: makeStubEl("body"),
        documentElement: makeStubEl("html"),
        addEventListener() {}
    };
    const navigator = {};
    const location = { protocol: "file:" };
    const names = [
        "AA_MASS", "WATER", "PKA_SETS", "PKA_SET_ORDER",
        "parseSeq", "countResidues", "molecularWeight", "effectiveCysCount",
        "netCharge", "isoelectricPoint",
        "piCleanLine", "piParseFasta", "piComputeBatch", "calcPiBatch",
        "calcMolar", "resetMolar", "onMolarModeChange", "fmtMolar",
        "DG_IUPAC_TO_BASES", "dgParseEntries", "dgDedup", "dgValidateEntries",
        "dgExpandDnaEntries", "dgBestCodons", "dgReverseTranslate", "dgTranslateDna", "dgBinom",
        "dgIupacFromBases", "dgEnumerateSubcubes", "dgBuildCandidates",
        "dgPrepareCandidates", "dgRemoveDominated", "dgGreedy",
        "dgRemoveRedundantCover", "dgExact", "dgSolveSet", "dgExpandPattern",
        "dgValidateStrict", "dgValidateSolution", "dgCompute", "dgCoverageIds", "dgVarPosText",
        "dgPatternHtml", "dgRenderTable", "dgRenderTransTable", "dgRenderResults",
        "dgBuildCsvText", "dgBuildFastaText", "dgBuildCopyText", "DG_MAX_EXTRA",
        "dgAaConsensusCodon", "dgAaExactCodon", "dgAaGcdDesign", "dgRenderAaGcd",
        "dgAaGcdBuildFastaText", "dgAaGcdBuildCsvText", "dgAaGcdBuildCopyText",
        "DG_MAX_AA_DEGEN", "dgExportCsv", "dgExportFasta", "dgCopyResults"
    ];
    const factory = new Function(
        "document", "window", "navigator", "location", "console", "alert",
        m[1] + "\nreturn {" + names.join(",") + ", get batchLastRun() { return piBatchLastRun; }, get dgLastRun() { return dgLastRun; }};"
    );
    const api = factory(document, globalThis, navigator, location, console, alert);
    api.document = document;
    api.alerts = alertStub.messages;
    return api;
}

const alertStub = { messages: [], fn: (msg) => { alertStub.messages.push(String(msg)); } };
function alert(msg) { alertStub.fn(msg); }

const A = loadApi();

let passed = 0, failed = 0;
const failures = [];
const filter = process.argv[2] || "";

function assert(cond, msg) {
    if (!cond) throw new Error(msg || "assertion failed");
}
function assertEq(got, want, msg) {
    if (got !== want) throw new Error((msg || "") + " expected " + JSON.stringify(want) + ", got " + JSON.stringify(got));
}
function assertClose(got, want, tol, msg) {
    if (!(Math.abs(got - want) <= tol)) throw new Error((msg || "") + " expected ≈" + want + ", got " + got);
}

function runTest(name, fn) {
    if (filter && !name.includes(filter)) return;
    try {
        fn();
        passed++;
        console.log("  ✓ " + name);
    } catch (e) {
        failed++;
        failures.push({ name, err: e });
        console.log("  ✗ " + name + " — " + e.message);
    }
}

const FASTA2 = ">seq1 first\nMALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKT\n>seq2 second\nEVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAK";

/* ── 解析 ── */
runTest("fasta: 标题行区分多条序列", () => {
    const entries = A.piParseFasta(FASTA2, "fasta");
    assertEq(entries.length, 2, "序列条数");
    assertEq(entries[0].id, "seq1 first", "第 1 条 ID");
    assertEq(entries[1].id, "seq2 second", "第 2 条 ID");
    assertEq(entries[0].seq.length, 54, "第 1 条长度");
    assert(entries[0].seq.startsWith("MALWMRLLPLL"), "第 1 条序列开头");
});

runTest("fasta: 多行序列拼接为一条", () => {
    const entries = A.piParseFasta(">a\nMALWM\nRLLPL\nLALLAL\n>b\nPEPTIDE\nPEPTIDE", "fasta");
    assertEq(entries.length, 2, "序列条数");
    assertEq(entries[0].seq, "MALWMRLLPLLALLAL", "多行拼接");
    assertEq(entries[1].seq, "PEPTIDEPEPTIDE", "多行拼接（第 2 条）");
});

runTest("fasta: 无标题行时整段视为一条序列", () => {
    const entries = A.piParseFasta("MALWMRLLPLLALLAL\nPEPTIDE", "fasta");
    assertEq(entries.length, 1, "序列条数");
    assertEq(entries[0].id, "unnamed", "ID");
    assertEq(entries[0].seq, "MALWMRLLPLLALLALPEPTIDE", "整段拼接");
});

runTest("fasta: 每行一条模式", () => {
    const entries = A.piParseFasta("PEPTIDE\nPEPTIDEK\nPEPTIDEKEE", "lines");
    assertEq(entries.length, 3, "序列条数");
    assertEq(entries[2].id, "seq3", "ID 编号");
    assertEq(entries[2].seq, "PEPTIDEKEE", "序列内容");
});

runTest("fasta: 非标准字符被过滤并计数", () => {
    const entries = A.piParseFasta(">x\nPEPT*IDE X", "fasta");
    assertEq(entries.length, 1, "序列条数");
    assertEq(entries[0].seq, "PEPTIDE", "过滤后序列");
    assertEq(entries[0].invalid, "X", "非标准字符记录");
});

runTest("fasta: 空输入返回空数组", () => {
    assertEq(A.piParseFasta("", "fasta").length, 0, "空输入");
    assertEq(A.piParseFasta("   \n  ", "fasta").length, 0, "空白输入");
});

runTest("fasta: 与单条 parseSeq 的清洗规则一致", () => {
    const single = A.parseSeq(">x\nPEPT*IDE X").seq;
    const batch = A.piParseFasta(">x\nPEPT*IDE X", "fasta")[0].seq;
    assertEq(batch, single, "批量/单条清洗结果");
});

/* ── 计算 ── */
runTest("calc: MW 与残基质量求和一致（PEPTIDE ≈ 799.83 Da）", () => {
    const mw = A.molecularWeight("PEPTIDE");
    assertClose(mw, 799.8328, 0.001, "PEPTIDE MW");
});

runTest("calc: 批量 MW/pI 与单条路径逐位一致", () => {
    const entries = A.piParseFasta(FASTA2, "fasta");
    const run = A.piComputeBatch(entries, "bjellqvist", "free");
    assertEq(run.successful, 2, "成功条数");
    for (const r of run.results) {
        assertEq(r.mw, A.molecularWeight(r.seq), "MW 一致性");
        assertEq(r.pI, A.isoelectricPoint(r.seq, "bjellqvist", "free"), "pI 一致性");
        for (const k of A.PKA_SET_ORDER) {
            assertEq(r.pkaPi[k], A.isoelectricPoint(r.seq, k, "free"), "pKa 参数集一致性：" + k);
        }
    }
});

runTest("calc: 预计算计数不改变 netCharge 结果", () => {
    const seq = A.piParseFasta(FASTA2, "fasta")[0].seq;
    const cnt = A.countResidues(seq);
    for (const pH of [0, 3.5, 7, 10.5, 14]) {
        assertEq(A.netCharge(seq, pH, "bjellqvist", "free", cnt),
            A.netCharge(seq, pH, "bjellqvist", "free"), "netCharge 一致性 pH=" + pH);
    }
});

runTest("calc: Cys 处理方式影响 pI", () => {
    const entries = A.piParseFasta(">c\nPEPTIDECPEPTIDEC", "fasta");
    const free = A.piComputeBatch(entries, "bjellqvist", "free").results[0].pI;
    const pair = A.piComputeBatch(entries, "bjellqvist", "pair").results[0].pI;
    const none = A.piComputeBatch(entries, "bjellqvist", "none").results[0].pI;
    assert(!(free === pair && pair === none), "三种 Cys 模式应给出不同 pI");
});

runTest("calc: 批量保留各参数集 pI 且顺序稳定", () => {
    const entries = A.piParseFasta(FASTA2, "fasta");
    const run = A.piComputeBatch(entries, "ipc_protein", "free");
    for (const r of run.results) {
        for (const k of A.PKA_SET_ORDER) {
            assert(typeof r.pkaPi[k] === "number" && isFinite(r.pkaPi[k]), "pKa pI 有效：" + k);
        }
        assertEq(r.pI, r.pkaPi.ipc_protein, "所选参数集即对应列");
    }
});

runTest("calc: 空序列被计入失败而非中断整批", () => {
    const run = A.piComputeBatch([{ id: "ok", seq: "PEPTIDE" }, { id: "bad", seq: "" }], "bjellqvist", "free");
    assertEq(run.total, 2, "总数");
    assertEq(run.successful, 1, "成功数");
    assertEq(run.failed, 1, "失败数");
    assertEq(run.errors[0].id, "bad", "失败 ID");
});

runTest("calc: 批量规模性能（200 条 × 约 300 aa）", () => {
    const base = A.piParseFasta(FASTA2, "fasta")[0].seq.repeat(6).slice(0, 300);
    const entries = [];
    for (let i = 0; i < 200; i++) entries.push({ id: "s" + i, seq: base });
    const t0 = Date.now();
    const run = A.piComputeBatch(entries, "bjellqvist", "free");
    const dt = Date.now() - t0;
    assertEq(run.successful, 200, "全部成功");
    assert(dt < 5000, "耗时 " + dt + "ms 应 < 5000ms");
});

runTest("ui: 批量计算渲染表格与汇总", () => {
    const doc = A.document;
    doc.getElementById("piBatchInput").value = FASTA2;
    doc.getElementById("piBatchMode").value = "fasta";
    doc.getElementById("pkaSet").value = "bjellqvist";
    doc.getElementById("pkaCysMode").value = "free";
    A.calcPiBatch();
    const table = doc.getElementById("piBatchTable").innerHTML;
    assert(table.includes("seq1 first") && table.includes("seq2 second"), "表格含两条序列 ID");
    assert(table.includes("54"), "表格含第 1 条长度");
    assert(doc.getElementById("piBatchSummary").innerHTML.includes("共 2 条序列"), "汇总文案");
    assertEq(A.batchLastRun.run.successful, 2, "批量结果条数");
});

runTest("ui: 空输入触发提示且不产生结果", () => {
    const doc = A.document;
    const before = A.alerts.length;
    doc.getElementById("piBatchInput").value = "   ";
    A.calcPiBatch();
    assert(A.alerts.length > before, "应弹出提示");
    assertEq(A.batchLastRun, null, "无结果");
});

/* ── 摩尔换算 ── */
function setMolarInputs(fields) {
    const doc = A.document;
    for (const [id, val] of Object.entries(fields)) doc.getElementById(id).value = String(val);
}
function molarStatsHtml() { return A.document.getElementById("molarStats").innerHTML; }
function molarDetailHtml() { return A.document.getElementById("molarDetail").innerHTML; }

runTest("molar: 质量 + 体积 → 浓度与物质的量 (1 mg / 1 mL, 100 kDa)", () => {
    A.resetMolar();
    setMolarInputs({
        molarMode: "mass_vol", mwInput: 100000,
        massValue: 1, massUnit: "mg", volValue: 1, volUnit: "mL"
    });
    A.calcMolar();
    const stats = molarStatsHtml();
    assert(stats.includes("10</b><span>物质的量 (nmol)"), "应为 10 nmol：" + stats);
    assert(stats.includes("10</b><span>摩尔浓度 (μM)"), "应为 10 μM");
    assert(stats.includes("1000</b><span>质量 (μg)"), "应为 1000 μg");
    assert(molarDetailHtml().includes("μmol") && molarDetailHtml().includes("pmol"), "明细表含多单位");
});

runTest("molar: 摩尔浓度 → 质量浓度 (1 μM, 50 kDa = 0.05 mg/mL)", () => {
    A.resetMolar();
    setMolarInputs({
        molarMode: "molar_to_mass_conc", mwInput: 50000,
        molarConcValue: 1, molarConcUnit: "uM"
    });
    A.calcMolar();
    assert(molarStatsHtml().includes("0.05</b><span>质量浓度 (mg/mL)"), "应为 0.05 mg/mL");
});

runTest("molar: 质量浓度 → 摩尔浓度 (1 mg/mL, 50 kDa = 20 μM)", () => {
    A.resetMolar();
    setMolarInputs({
        molarMode: "mass_conc_to_molar", mwInput: 50000,
        massConcValue: 1, massConcUnit: "mg/mL"
    });
    A.calcMolar();
    assert(molarStatsHtml().includes("20</b><span>摩尔浓度 (μM)"), "应为 20 μM");
});

runTest("molar: 物质的量 → 质量 (10 pmol, 100 kDa = 1 μg)", () => {
    A.resetMolar();
    setMolarInputs({
        molarMode: "moles_to_mass", mwInput: 100000,
        molesValue: 10, molesUnit: "pmol"
    });
    A.calcMolar();
    assert(molarStatsHtml().includes("1</b><span>质量 (μg)"), "应为 1 μg");
});

runTest("molar: 单位换算正确 (1 g/L = 1 mg/mL = 1000 μg/mL)", () => {
    A.resetMolar();
    setMolarInputs({
        molarMode: "mass_conc_to_molar", mwInput: 50000,
        massConcValue: 1, massConcUnit: "g/L"
    });
    A.calcMolar();
    assert(molarStatsHtml().includes("1</b><span>质量浓度 (mg/mL)"), "g/L→mg/mL");
    assert(molarStatsHtml().includes("1000</b><span>质量浓度 (μg/mL)"), "→μg/mL");
});

runTest("molar: 缺少分子量时提示错误", () => {
    A.resetMolar();
    A.document.getElementById("seqInput").value = "";
    setMolarInputs({ molarMode: "mass_vol", mwInput: "", massValue: 1, massUnit: "mg" });
    A.calcMolar();
    assert(A.document.getElementById("errorArea").textContent.includes("分子量"), "应提示分子量");
});

runTest("molar: 数值格式化覆盖科学计数与大数", () => {
    assertEq(A.fmtMolar(0.000012345), "1.2345e-5", "小数转科学计数");
    assertEq(A.fmtMolar(123456), "1.2346e+5", "大数转科学计数");
    assertEq(A.fmtMolar(1.23456), "1.235", "常规保留 4 位有效数字");
    assertEq(A.fmtMolar(0), "0", "零值");
});

/* ── 简并序列设计 ── */
runTest("degen: IUPAC 映射与模式展开", () => {
    assertEq(A.dgIupacFromBases("TG"), "K", "G/T → K");
    assertEq(A.dgIupacFromBases("CT"), "Y", "C/T → Y");
    const exp = A.dgExpandPattern("ATGWW");
    assertEq(exp.length, 4, "2 个 W 展开为 4 条");
    for (const s of ["ATGAA", "ATGAT", "ATGTA", "ATGTT"]) {
        assert(exp.includes(s), "展开应含 " + s);
    }
});

runTest("degen: 解析、U→T、非法字符与等长校验", () => {
    assertEq(A.dgParseEntries(">a\nACGU", "dna")[0].seq, "ACGT", "DNA 模式 U→T");
    const entries = A.dgParseEntries(">a\nACGT\n>a2\nACGT\n>b\nACGA", "dna");
    const val = A.dgValidateEntries(entries, "dna");
    assertEq(val.ok, true, "等长序列应通过");
    assertEq(val.length, 4, "长度");
    const uniq = A.dgDedup(val.good);
    assertEq(uniq.length, 2, "去重后条数");
    assertEq(uniq[0].ids.join(","), "a,a2", "重复序列 ID 合并");

    const badLen = A.dgValidateEntries(A.dgParseEntries(">a\nACGT\n>b\nACG", "dna"), "dna");
    assertEq(badLen.ok, false, "不等长应失败");
    assert(badLen.error.includes("不一致"), "应提示长度不一致");

    const badChar = A.dgValidateEntries(A.dgParseEntries(">a\nACGTX\n>b\nACGT", "dna"), "dna");
    assertEq(badChar.ok, true, "含非法字符的序列仍可处理其余序列");
    assertEq(badChar.good.length, 1, "有效序列条数");
    assertEq(badChar.bad.length, 1, "忽略序列条数");
    assertEq(badChar.bad[0].invalid, "X", "记录非法字符");
});

runTest("degen: 严格子立方体压缩（6 条 → 2 条，无额外组合）", () => {
    const raw = ">seq1\nATGAAACCCGGGTTTAA\n>seq2\nATGAAACCCGGGTTTAT\n" +
        ">seq3\nATGAAACCCGGGTTTTA\n>seq4\nATGAAACCCGGGTTTTT\n" +
        ">seq5\nATGAAACCCGGGCCCAA\n>seq6\nATGAAACCCGGGCCCAT";
    const run = A.dgCompute(raw, "dna", 0, null);
    assertEq(run.unique.length, 6, "唯一序列数");
    assertEq(run.partition.solution.length, 2, "分区模式数");
    assertEq(run.cover.solution.length, 2, "覆盖模式数");
    assertEq(run.partition.solution.reduce((s, c) => s + c.degeneracy, 0), 6, "分区模式简并度之和");
    A.dgValidateStrict(run.partition.solution, run.seqs, "partition");
    A.dgValidateStrict(run.cover.solution, run.seqs, "cover");
    const patterns = run.partition.solution.map(c => c.pattern).sort();
    assert(patterns.includes("ATGAAACCCGGGTTTWW"), "应含 TTTWW 模式：" + patterns);
    assert(patterns.includes("ATGAAACCCGGGCCCAW"), "应含 CCCA W 模式：" + patterns);
});

runTest("degen: 枚举、求解与严格校验拒绝额外组合", () => {
    const seqs = ["AAAA", "AAAT", "AATA", "AATT"];
    const info = A.dgEnumerateSubcubes(seqs, 0);
    const found = info.candidates.find(c => c.pattern === "AAWW");
    assert(found, "应枚举出 AAWW");
    assertEq(found.cover.length, 4, "AAWW 覆盖 4 条");
    assertEq(found.degeneracy, 4, "AAWW 简并度");
    const sol = A.dgSolveSet(seqs, 0, "partition");
    assertEq(sol.solution.length, 1, "应压缩为 1 条模式");
    assertEq(sol.solution[0].pattern, "AAWW", "模式内容");

    let threw = false;
    try {
        A.dgValidateStrict([{ pattern: "AANN", cover: [0, 1, 2, 3], degeneracy: 16, varPos: [2, 3] }], seqs, "partition");
    } catch (e) {
        threw = true;
    }
    assert(threw, "含额外组合的模式应被拒绝");
});

runTest("degen: 最大可变位点限制候选枚举", () => {
    const seqs = A.dgParseEntries(">a\nAAAA\n>b\nAAAT\n>c\nAATA\n>d\nATAA\n>e\nTAAA", "dna").map(e => e.seq);
    const info = A.dgEnumerateSubcubes(seqs, 1);
    assertEq(info.Kmax, 1, "Kmax 受 maxVar 限制");
    assert(info.candidates.every(c => c.varPos.length <= 1), "候选可变位点均 ≤ 1");
});

runTest("degen: 按物种偏好反向翻译", () => {
    const best = A.dgBestCodons("ecoli");
    assertEq(best["M"], "ATG", "M");
    assertEq(best["K"], "AAA", "K");
    assertEq(best["A"], "GCA", "A");
    assertEq(best["G"], "GGT", "G");
    assertEq(best["Q"], "CAG", "Q");
    assertEq(best["H"], "CAT", "H");
    assertEq(best["*"], "TAA", "终止密码子");
});

runTest("degen: 氨基酸 → DNA 反向翻译并严格压缩", () => {
    const raw = ">pep1\nMKTAYIAKQR\n>pep2\nMKTGYIAKQR\n" +
        ">pep3\nMKTAYIAKHR\n>pep4\nMKTGYIAKHR";
    const run = A.dgCompute(raw, "aa", 0, "ecoli");
    assertEq(run.mode, "aa", "模式");
    assertEq(run.length, 30, "反向翻译 DNA 长度");
    assertEq(run.unique.length, 4, "唯一蛋白数");
    for (const u of run.unique) {
        assertEq(u.dna.length, 30, "DNA 长度");
        assertEq(A.dgTranslateDna(u.dna), u.seq, "反向翻译回译一致");
    }
    assertEq(run.partition.solution.length, 2, "4 条 AA 应压缩为 2 条");
    assertEq(run.cover.solution.length, 2, "覆盖模式数");
    assert(run.partition.solution.every(c => c.degeneracy === 2), "每个模式覆盖 2 条");
    assert(run.partition.solution.some(c => c.pattern.includes("K")), "Q/H 差异应形成 K");
    A.dgValidateStrict(run.partition.solution, run.seqs, "partition");
    A.dgValidateStrict(run.cover.solution, run.seqs, "cover");
});

runTest("degen: 空输入与不等长输入报错", () => {
    let threw = false;
    try { A.dgCompute("   ", "dna", 0, null); } catch (e) {
        threw = true;
        assert(e.message.includes("没有有效序列"), "应提示无有效序列");
    }
    assert(threw, "空输入应抛错");

    threw = false;
    try { A.dgCompute(">a\nACGT\n>b\nACG", "dna", 0, null); } catch (e) {
        threw = true;
        assert(e.message.includes("长度不一致"), "应提示长度不一致");
    }
    assert(threw, "不等长输入应抛错");
});

runTest("degen: CSV / FASTA / 复制文本导出内容", () => {
    const run = A.dgCompute(">s1\nAAAA\n>s2\nAAAT\n", "dna", 0, null);
    const csv = A.dgBuildCsvText(run);
    assert(csv.startsWith("方案,序号,简并模式"), "CSV 表头");
    assert(csv.includes("分区,1,AAAW"), "CSV 分区行");
    assert(csv.includes("覆盖,1,AAAW"), "CSV 覆盖行");
    const fasta = A.dgBuildFastaText(run);
    assert(fasta.includes(">partition_1"), "FASTA 分区标题");
    assert(fasta.includes(">cover_1"), "FASTA 覆盖标题");
    assert(fasta.includes("AAAW"), "FASTA 模式");
    const copy = A.dgBuildCopyText(run);
    assert(copy.includes("简并序列设计结果"), "复制文本标题");
    assert(copy.includes("分区模式: 1 条"), "复制文本分区计数");
    assert(copy.includes("覆盖模式: 1 条"), "复制文本覆盖计数");
});

runTest("degen: UI 渲染分区/覆盖/转译表与统计", () => {
    const raw = ">pep1\nMKTAYIAKQR\n>pep2\nMKTGYIAKQR\n" +
        ">pep3\nMKTAYIAKHR\n>pep4\nMKTGYIAKHR";
    const run = A.dgCompute(raw, "aa", 0, "ecoli");
    A.dgRenderResults(run);
    const doc = A.document;
    const pTable = doc.getElementById("dgPartitionTable").innerHTML;
    const cTable = doc.getElementById("dgCoverTable").innerHTML;
    assert(pTable.includes("pep1"), "分区表含序列 ID");
    assert(pTable.includes("dg-var"), "分区表高亮简并位点");
    assert(cTable.includes("重复覆盖"), "覆盖表含重复覆盖列");
    const trans = doc.getElementById("dgTransTable").innerHTML;
    const u = run.unique.find(x => x.seq === "MKTAYIAKQR");
    assert(trans.includes(u.dna), "转译表含反向翻译 DNA");
    assert(doc.getElementById("dgStats").innerHTML.includes("2</b><span>分区模式数"), "统计含分区模式数");
    assert(doc.getElementById("dgSummary").innerHTML.includes("严格模式"), "汇总含严格模式说明");
    assert(doc.getElementById("dgSummary").innerHTML.includes("实际可变位点上限：<b>2</b>"), "汇总含实际可变位点上限");
    assertEq(A.dgLastRun, run, "保存最近一次结果");
});

runTest("degen: 宽松模式允许每条模式额外 1 条组合", () => {
    const raw = ">s1\nAAGC\n>s2\nAATC\n>s3\nAATT";
    const strict = A.dgCompute(raw, "dna", 0, null, 0);
    assertEq(strict.partition.solution.length, 2, "严格分区应为 2 条");
    assertEq(strict.cover.solution.length, 2, "严格覆盖应为 2 条");
    assert(!strict.partition.solution.some(c => c.pattern === "AAKY"), "严格模式不应产生 AAKY");

    const loose = A.dgCompute(raw, "dna", 0, null, 1);
    assertEq(loose.unique.length, 3, "唯一序列数");
    assertEq(loose.maxExtra, 1, "宽松度");
    assertEq(loose.partition.solution.length, 1, "宽松分区应为 1 条");
    assertEq(loose.cover.solution.length, 1, "宽松覆盖应为 1 条");
    assertEq(loose.partition.solution[0].pattern, "AAKY", "宽松模式");
    assertEq(loose.partition.solution[0].extra, 1, "额外组合数");
    A.dgValidateSolution(loose.partition.solution, loose.seqs, "partition", 1);
    A.dgValidateSolution(loose.cover.solution, loose.seqs, "cover", 1);

    let threw = false;
    try { A.dgValidateSolution(loose.partition.solution, loose.seqs, "partition", 0); } catch (e) {
        threw = true;
    }
    assert(threw, "宽松结果不应通过严格校验");
});

runTest("degen: IUPAC 输入展开后宽松合并", () => {
    const raw = ">a\nAAKC\n>b\nAATY";
    const loose = A.dgCompute(raw, "dna", 0, null, 1);
    assertEq(loose.hasIupac, true, "识别 IUPAC 输入");
    assertEq(loose.entries.length, 2, "输入模式数");
    assertEq(loose.unique.length, 3, "展开后唯一序列数");
    const bySeq = new Map(loose.unique.map(u => [u.seq, u.ids]));
    assertEq(bySeq.get("AAGC").join(","), "a", "AAGC 来源");
    assertEq(bySeq.get("AATC").join(","), "a,b", "AATC 来源");
    assertEq(bySeq.get("AATT").join(","), "b", "AATT 来源");
    assertEq(loose.partition.solution.length, 1, "宽松分区 1 条");
    assertEq(loose.partition.solution[0].pattern, "AAKY", "合并模式");
    assertEq(A.dgCoverageIds(loose.partition.solution[0], loose.unique).join(","), "a,b", "覆盖 ID");

    const strict = A.dgCompute(raw, "dna", 0, null, 0);
    assertEq(strict.unique.length, 3, "严格模式同样展开");
    assertEq(strict.partition.solution.length, 2, "严格分区 2 条");
    assert(!strict.partition.solution.some(c => c.pattern === "AAKY"), "严格模式不合并 AAKY");
});

runTest("degen: 宽松度上限、导出与总额外", () => {
    let threw = false;
    try {
        A.dgCompute(">a\nAAGC\n>b\nAATC\n>c\nAATT", "dna", 0, null, A.DG_MAX_EXTRA + 1);
    } catch (e) {
        threw = true;
        assert(e.message.includes("宽松度超过上限"), "应提示宽松度上限");
    }
    assert(threw, "超过上限应抛错");

    const run = A.dgCompute(">a\nAAGC\n>b\nAATC\n>c\nAATT", "dna", 0, null, 1);
    const csv = A.dgBuildCsvText(run);
    assert(csv.includes("AAKY,3,3,4,"), "CSV 含宽松模式行");
    assert(csv.includes("a;b;c,1"), "CSV 含额外组合 1");
    const fasta = A.dgBuildFastaText(run);
    assert(fasta.includes("extra=1"), "FASTA 含额外数");
    const copy = A.dgBuildCopyText(run);
    assert(copy.includes("每条模式最多 1 条额外组合"), "复制文本含宽松度");
    assert(copy.includes("总额外 1"), "复制文本含总额外");
});

runTest("degen: UI 渲染宽松模式与额外数", () => {
    const run = A.dgCompute(">a\nAAGC\n>b\nAATC\n>c\nAATT", "dna", 0, null, 1);
    A.dgRenderResults(run);
    const doc = A.document;
    assert(doc.getElementById("dgSummary").innerHTML.includes("宽松模式"), "汇总含宽松模式");
    assert(doc.getElementById("dgSummary").innerHTML.includes("总额外 <b>1</b>"), "汇总含总额外");
    const table = doc.getElementById("dgPartitionTable").innerHTML;
    assert(table.includes(A.dgPatternHtml("AAKY")), "表格含宽松模式");
    assert(table.includes("dg-var"), "表格高亮简并位点");
    assertEq(A.dgLastRun, run, "保存最近一次结果");
});

/* ── 简并序列：密码子公约数模式（氨基酸策略 GCD） ── */
runTest("degen: GCD 模式 - 单一氨基酸位点", () => {
    const info = A.dgAaConsensusCodon(["A"]);
    assertEq(info.pattern, "GCN", "Ala -> GCN");
    assertEq(info.degeneracy, 4, "简并度 4");
    const info2 = A.dgAaConsensusCodon(["G"]);
    assertEq(info2.pattern, "GGN", "Gly -> GGN");
    assertEq(info2.degeneracy, 4, "简并度 4");
    const info3 = A.dgAaConsensusCodon(["M"]);
    assertEq(info3.pattern, "ATG", "Met -> ATG");
    assertEq(info3.degeneracy, 1, "简并度 1");
    const info4 = A.dgAaConsensusCodon(["*"]);
    assertEq(info4.pattern, "TRR", "Stop -> TRR");
    assertEq(info4.degeneracy, 4, "简并度 4");
});

runTest("degen: GCD 模式 - 多氨基酸位点", () => {
    const info = A.dgAaConsensusCodon(["A", "G"]);
    assertEq(info.pattern, "GSN", "Ala+Gly -> GSN");
    assertEq(info.degeneracy, 8, "简并度 8");
    const info2 = A.dgAaConsensusCodon(["I", "L"]);
    assertEq(info2.pattern, "HTN", "Ile+Leu -> HTN");
    assertEq(info2.degeneracy, 12, "简并度 12");
    // 额外氨基酸/密码子检查
    const exp = A.dgExpandPattern(info2.pattern);
    const aaProduced = new Set(exp.map(c => A.dgTranslateDna(c)));
    const extraAa = Array.from(aaProduced).filter(a => !["I", "L"].includes(a));
    assert(extraAa.includes("F"), "Ile+Leu 会产生 Phe 作为额外氨基酸");
});

runTest("degen: GCD 模式 - 精确密码子（无额外氨基酸）", () => {
    const ag = A.dgAaExactCodon(["A", "G"]);
    assertEq(ag.pattern, "GSN", "Ala+Gly -> GSN");
    assertEq(ag.degeneracy, 8, "简并度 8");
    assertEq(ag.aas.join(""), "AG", "展开后只有 A/G");

    const qh = A.dgAaExactCodon(["Q", "H"]);
    assertEq(qh.pattern, "CAN", "Gln+His -> CAN");
    assertEq(qh.aas.join(""), "HQ", "展开后只有 H/Q");

    const r = A.dgAaExactCodon(["R"]);
    assertEq(r.pattern, "CGN", "Arg -> CGN");
    assertEq(r.aas.join(""), "R", "展开后只有 R");

    const l = A.dgAaExactCodon(["L"]);
    assertEq(l.pattern, "CTN", "Leu -> CTN");
    assertEq(l.aas.join(""), "L", "展开后只有 L");

    const i = A.dgAaExactCodon(["I"]);
    assertEq(i.pattern, "ATH", "Ile -> ATH（DNA 记法）");
    assertEq(i.aas.join(""), "I", "展开后只有 I");

    const s = A.dgAaExactCodon(["S"]);
    assertEq(s.pattern, "TCN", "Ser -> TCN（DNA 记法）");
    assertEq(s.aas.join(""), "S", "展开后只有 S");

    const il = A.dgAaExactCodon(["I", "L"]);
    assertEq(il.pattern, "MTH", "Ile+Leu -> MTH（无额外氨基酸）");
    assertEq(il.degeneracy, 6, "简并度 6");
    assertEq(il.aas.join(""), "IL", "展开后只有 I/L");

    assertEq(A.dgAaExactCodon(["G", "T"]), null, "Gly+Thr 无精确密码子");
});

runTest("degen: GCD 模式 - 精确模式不含额外氨基酸", () => {
    const raw = ">s1\nMKTAYIAKQR\n>s2\nMKTGYIAKQR\n>s3\nMKTAYIAKHR\n>s4\nMKTGYIAKHR";
    const run = A.dgAaGcdDesign(raw);
    for (const c of run.partition.solution.concat(run.cover.solution)) {
        const covered = new Set(c.cover.map(i => run.unique[i].seq));
        const proteins = new Set(A.dgExpandPattern(c.dnaPattern).map(x => A.dgTranslateDna(x)));
        for (const p of proteins) {
            assert(covered.has(p), "模式展开了输入中不存在的蛋白 " + p);
        }
        assertEq(proteins.size, c.degeneracy, "DNA 简并度等于 AA 组合数");
    }
});

runTest("degen: GCD 模式 - 完整设计与输出", () => {
    const raw = ">s1\nMKTAYIAKQR\n>s2\nMKTGYIAKQR\n>s3\nMKTAYIAKHR\n>s4\nMKTGYIAKHR";
    const run = A.dgAaGcdDesign(raw);
    assertEq(run.strategy, "gcd", "策略标识");
    assertEq(run.unique.length, 4, "4 条唯一蛋白");
    assertEq(run.length, 10, "蛋白长度");
    assertEq(run.dnaLength, 30, "DNA 长度");
    assert(run.degeneracy > 1, "有简并度");
    assertEq(run.positions.length, 10, "10 个位点");
    // 检查第 4 位 (A/G) -> GSN
    const pos4 = run.positions[3];
    assertEq(pos4.pattern, "GSN", "第 4 位 A/G -> GSN");
    // 第 9 位 (Q/H) -> CAN
    const pos9 = run.positions[8];
    assertEq(pos9.pattern, "CAN", "第 9 位 Q/H -> CAN");
    // 第 10 位 (R) -> 冗余参考 MGN（含额外 S），精确应为 CGN
    const pos10 = run.positions[9];
    assertEq(pos10.pattern, "MGN", "第 10 位 R -> 冗余参考 MGN");
    assert(pos10.extraAa.includes("S"), "第 10 位冗余参考额外氨基酸含 S");
    assert(pos10.extraCodons >= 2, "额外密码子非负");
    assertEq(pos10.exactPattern, "CGN", "第 10 位精确密码子 CGN");
    assertEq(pos10.exactAvailable, true, "第 10 位可精确编码");
    assertEq(run.consensus.positions[3].exactPattern, "GSN", "第 4 位精确密码子 GSN");
    assertEq(run.consensus.positions[8].exactPattern, "CAN", "第 9 位精确密码子 CAN");
    // 这组 4 条正好是一个子立方体（第 4、9 位可变），应得到 1 条模式且无额外 AA
    assertEq(run.partition.solution.length, 1, "分区 1 条模式");
    assertEq(run.cover.solution.length, 1, "覆盖 1 条模式");
    const pat = run.partition.solution[0];
    assertEq(pat.extra, 0, "严格模式无额外 AA 组合");
    assertEq(pat.degeneracy, 4, "AA 组合数 4");
    assert(pat.aaPattern.includes("[AG]"), "AA 模式含 [AG]");
    assert(pat.dnaPattern.includes("GSN"), "简并 DNA 含 GSN");
    assert(pat.dnaPattern.includes("CAN"), "简并 DNA 含 CAN");
    assertEq(pat.cover.length, 4, "覆盖 4 条唯一蛋白");
    // 导出 CSV/FASTA/复制
    const csv = A.dgAaGcdBuildCsvText(run);
    assert(csv.includes("GSN"), "CSV 含 GSN");
    assert(csv.includes("CAN"), "CSV 含 CAN");
    assert(csv.includes("精确密码子"), "CSV 含精确密码子列");
    assert(csv.includes("AA模式"), "CSV 含方案表头");
    const fasta = A.dgAaGcdBuildFastaText(run);
    assert(fasta.startsWith(">partition_1"), "FASTA 以分区模式开头");
    assert(!fasta.includes(">degenerate_codon"), "FASTA 不再含单条合并参考");
    assert(fasta.includes(">cover_1"), "FASTA 含覆盖模式");
    const copy = A.dgAaGcdBuildCopyText(run);
    assert(copy.includes("密码子公约数简并"), "复制文本含标题");
    assert(copy.includes("【逐位点参考】"), "复制文本含逐位点参考");
    assert(copy.includes("精确密码子"), "复制文本含精确密码子");
    assert(copy.includes("分区模式: 1 条"), "复制文本含分区数");
});

runTest("degen: GCD 模式 - 交集为空则拆成多条模式", () => {
    const raw = ">a\nAAG\n>b\nAAT\n>c\nGGC";
    const run = A.dgAaGcdDesign(raw, 0, 0);
    assertEq(run.unique.length, 3, "3 条唯一蛋白");
    assertEq(run.partition.solution.length, 3, "无精确交集时严格分区拆成 3 条");
    assertEq(run.cover.solution.length, 3, "无精确交集时严格覆盖拆成 3 条");
    const covered = new Set();
    for (const c of run.partition.solution) {
        assertEq(c.extra, 0, "严格模式额外 AA 为 0");
        assertEq(c.degeneracy, 1, "单蛋白模式 AA 组合数为 1");
        assertEq(c.dnaPattern.length, 9, "DNA 模式长度 9");
        for (const i of c.cover) covered.add(i);
    }
    assertEq(covered.size, 3, "覆盖全部 3 条蛋白");
});

runTest("degen: GCD 模式 - 宽松度合并子立方体", () => {
    const raw = ">a\nAA\n>b\nAG\n>c\nGA";
    const strict = A.dgAaGcdDesign(raw, 0, 0);
    assertEq(strict.partition.solution.length, 2, "严格分区 2 条");
    const loose = A.dgAaGcdDesign(raw, 0, 1);
    assertEq(loose.partition.solution.length, 1, "宽松分区 1 条");
    assertEq(loose.cover.solution.length, 1, "宽松覆盖 1 条");
    const pat = loose.partition.solution[0];
    assertEq(pat.degeneracy, 4, "AA 组合数 4");
    assertEq(pat.extra, 1, "额外 AA 组合 1");
    assertEq(pat.cover.length, 3, "覆盖 3 条");
    assert(pat.aaPattern.includes("[AG]"), "AA 模式含 [AG]");
    assertEq(pat.dnaPattern, "GSNGSN", "两个 [AG] 位点都用精确 GSN");
});

runTest("degen: GCD 模式 - UI 渲染", () => {
    const raw = ">s1\nMKTAYIAKQR\n>s2\nMKTGYIAKQR\n>s3\nMKTAYIAKHR\n>s4\nMKTGYIAKHR";
    const run = A.dgAaGcdDesign(raw);
    A.dgRenderAaGcd(run);
    const doc = A.document;
    assert(doc.getElementById("dgAaGcdCard").style.display === "block", "参考卡片显示");
    const table = doc.getElementById("dgAaGcdTable").innerHTML;
    assert(table.includes(A.dgPatternHtml("GSN")), "逐位点表含精确 GSN");
    assert(table.includes(A.dgPatternHtml("CAN")), "逐位点表含精确 CAN");
    assert(table.includes(A.dgPatternHtml("CGN")), "逐位点表含精确 CGN");
    assert(table.includes(A.dgPatternHtml("MGN")), "逐位点表含冗余参考 MGN");
    assert(doc.getElementById("dgAaGcdStats").style.display === "grid", "参考统计显示");
    assert(doc.getElementById("dgAaGcdSummary").innerHTML.includes("精确"), "参考汇总含精确说明");
    assert(doc.getElementById("dgAaGcdSummary").innerHTML.includes("拆分"), "参考汇总含拆分说明");
    assert(doc.getElementById("dgResultCard").style.display === "block", "分区/覆盖卡片显示");
    assert(doc.getElementById("dgStats").style.display === "grid", "方案统计显示");
    const part = doc.getElementById("dgPartitionTable").innerHTML;
    assert(part.includes("[AG]"), "分区表含 AA 模式");
    assert(part.includes(A.dgPatternHtml("GSN")), "分区表含简并 DNA");
    assertEq(A.dgLastRun, run, "保存最近结果");
});

runTest("degen: GCD 模式 - 导出分发", () => {
    const run = A.dgAaGcdDesign(">a\nA\n>b\nG");
    A.dgRenderAaGcd(run); // 设置 dgLastRun
    // We cannot easily test blob creation in Node, but we can ensure no throw
    try { A.dgExportCsv(); } catch (e) { assert(false, "CSV 导出不应抛错: " + e); }
    try { A.dgExportFasta(); } catch (e) { assert(false, "FASTA 导出不应抛错: " + e); }
    try { A.dgCopyResults(); } catch (e) { assert(false, "复制不应抛错: " + e); }
});

console.log("");
console.log(failed === 0
    ? "全部通过：" + passed + " 个用例"
    : "通过 " + passed + " 个，失败 " + failed + " 个");
if (failures.length) {
    for (const f of failures) console.log("  - " + f.name + ": " + f.err.stack);
    process.exit(1);
}
