/**
 * neo/ 内の hpp 間の依存グラフ構築
 */
import fs from 'fs'
import path from 'path'

const ROOT = path.resolve(__dirname, '../..')
const SRC_DIR = path.join(ROOT, 'neo')

export interface DependencyGraph {
  dependsOn: Record<string, string[]>
  requiredBy: Record<string, string[]>
  transitiveDeps: Record<string, Set<string>>
  transitiveRequiredBy: Record<string, Set<string>>
}

/** 依存関係グラフのページが読む、ヘッダごとの要約。 */
export interface GraphHeader {
  /** 直接 include しているヘッダ。 */
  deps: string[]
  /** 直接 include している側のヘッダ。 */
  reqBy: string[]
  /** 閉包 (自分と推移依存) のファイルの大きさの合計。 */
  raw: number
  /** 閉包をコメント抜きで詰めた大きさ。Codeforces の 64 KB と見比べるための概算。 */
  stripped: number
}

export interface GraphData {
  schema: 1
  generated_at: string
  headers: Record<string, GraphHeader>
}

/**
 * C++ のソースからコメントを外し、行を詰めた UTF-8 の大きさ。
 * 手元で数えた値 (segtree/ の全部で 128.3 KB) と合わせるため、行の前後の空白も落とす。
 */
function strippedBytes(text: string): number {
  const lines = text
    .replace(/\/\*[\s\S]*?\*\//g, "")
    .replace(/\/\/[^\n]*/g, "")
    .split("\n")
    .map((line) => line.trim())
    .filter((line) => line.length > 0)
  return Buffer.byteLength(lines.join("\n"), "utf-8")
}

/** サイトの依存関係ページが読む JSON を作る。 */
export function buildGraphData(graph: DependencyGraph): GraphData {
  const headers: Record<string, GraphHeader> = {}
  const paths = new Set([
    ...Object.keys(graph.dependsOn),
    ...Object.keys(graph.requiredBy),
  ])
  for (const hpp of [...paths].sort()) {
    let raw = 0
    let stripped = 0
    const seen = new Set<string>()
    for (const file of [hpp, ...(graph.transitiveDeps[hpp] || [])]) {
      if (seen.has(file)) continue
      seen.add(file)
      const abs = path.join(ROOT, file)
      if (!fs.existsSync(abs)) continue
      raw += fs.statSync(abs).size
      stripped += strippedBytes(fs.readFileSync(abs, "utf-8"))
    }
    headers[hpp] = {
      deps: graph.dependsOn[hpp] || [],
      reqBy: graph.requiredBy[hpp] || [],
      raw,
      stripped,
    }
  }
  return {
    schema: 1,
    generated_at: new Date().toISOString(),
    headers,
  }
}

export function buildDependencyGraph(): DependencyGraph {
  const dependsOn: Record<string, string[]> = {}
  const requiredBy: Record<string, string[]> = {}

  function scan(dir: string) {
    for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
      const full = path.join(dir, entry.name)
      if (entry.isDirectory()) scan(full)
      else if (entry.name.endsWith('.hpp')) {
        const content = fs.readFileSync(full, 'utf-8')
        const rel = path.relative(ROOT, full)
        const deps: string[] = []
        for (const m of content.matchAll(/#include\s+"(neo\/[^"]+\.hpp)"/g)) deps.push(m[1])
        dependsOn[rel] = deps
        for (const dep of deps) {
          if (!requiredBy[dep]) requiredBy[dep] = []
          requiredBy[dep].push(rel)
        }
      }
    }
  }
  scan(SRC_DIR)
  for (const key of Object.keys(dependsOn)) dependsOn[key].sort()
  for (const key of Object.keys(requiredBy)) requiredBy[key].sort()

  const transitiveDeps: Record<string, Set<string>> = {}
  function getTransitive(hpp: string, visited: Set<string>): Set<string> {
    if (transitiveDeps[hpp]) return transitiveDeps[hpp]
    if (visited.has(hpp)) return new Set()
    visited.add(hpp)
    const result = new Set<string>()
    for (const dep of dependsOn[hpp] || []) {
      result.add(dep)
      for (const t of getTransitive(dep, visited)) result.add(t)
    }
    transitiveDeps[hpp] = result
    return result
  }
  for (const hpp of Object.keys(dependsOn)) getTransitive(hpp, new Set())

  const transitiveRequiredBy: Record<string, Set<string>> = {}
  function getTransitiveReqBy(hpp: string, visited: Set<string>): Set<string> {
    if (transitiveRequiredBy[hpp]) return transitiveRequiredBy[hpp]
    if (visited.has(hpp)) return new Set()
    visited.add(hpp)
    const result = new Set<string>()
    for (const req of requiredBy[hpp] || []) {
      result.add(req)
      for (const t of getTransitiveReqBy(req, visited)) result.add(t)
    }
    transitiveRequiredBy[hpp] = result
    return result
  }
  const allHpps = new Set([...Object.keys(dependsOn), ...Object.keys(requiredBy)])
  for (const hpp of allHpps) getTransitiveReqBy(hpp, new Set())

  return { dependsOn, requiredBy, transitiveDeps, transitiveRequiredBy }
}
