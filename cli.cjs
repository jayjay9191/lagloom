// One request per JSON line. Run moon build --target js --release first.
const api = require('./_build/js/release/build/bridge/bridge.js')
const flag = process.argv[2]
const windowSize = Number(process.argv[3])
const review = flag === '--review' && process.argv.length === 3
const clip = flag === '--clip' && process.argv.length === 3
const check = flag === '--check' && process.argv.length === 3
const baseline = Number(process.argv[4] ?? 0)
const hasWindow = /^[0-9]+$/.test(process.argv[3]) && windowSize >= 16 && windowSize <= 262144
const hasBaseline = /^-?[0-9]+$/.test(process.argv[4]) && Math.abs(baseline)<=2147483647
const drift = flag === '--drift' && hasWindow && (process.argv.length === 4 ||
  (process.argv.length === 5 && hasBaseline))
const start = Number(process.argv[5]), count = Number(process.argv[6])
const align = flag === '--align' && hasWindow && hasBaseline && process.argv.length === 7 &&
  /^[0-9]+$/.test(process.argv[5]) && start<=2147483647 &&
  /^[0-9]+$/.test(process.argv[6]) && count>=1 && count<=262144
if (process.argv.length !== 2 && !review && !check && !clip && !drift && !align) {
  console.error("usage: node cli.cjs [--check|--review|--clip|--drift WINDOW [BASELINE]|--align WINDOW BASELINE START COUNT]"); process.exit(2)
}
let seen = false, firstLine = true
function checkLine(line) {
  if (firstLine) line = line.replace(/^\uFEFF/, '')
  firstLine = false
  if (/^[ \t\r]*$/.test(line)) return
  seen = true
  const output = review ? api.review(line) : align ? api.align(line, windowSize, baseline, start, count) :
    drift ? api.drift_at(line, windowSize, baseline) : clip ? api.clip(line) : api.run(line)
  console.log(output)
  if (output === 'null') process.exitCode = 2
  else if (review && JSON.parse(output).advice !== 'shift') process.exitCode ||= 1
  else if (check && !JSON.parse(output).reliable && !process.exitCode) process.exitCode = 1
}

// JSONL splits at LF only. readline also splits at U+2028 and U+2029.
let tail = ''
process.stdin.setEncoding('utf8').on('data', chunk => {
  const lines = (tail + chunk).split('\n')
  tail = lines.pop()
  for (const line of lines) checkLine(line)
}).on('end', () => {
  if (tail) checkLine(tail)
  if (!seen) process.exitCode = 2
})
