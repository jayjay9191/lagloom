// One request per JSON line. Run moon build --target js --release first.
const api = require('./_build/js/release/build/bridge/bridge.js')
const input = require('node:readline').createInterface({input:process.stdin, crlfDelay:Infinity})
const flag = process.argv[2]
const windowSize = Number(process.argv[3])
const clip = flag === '--clip' && process.argv.length === 3
const check = flag === '--check' && process.argv.length === 3
const baseline = Number(process.argv[4] ?? 0)
const drift = flag === '--drift' && (process.argv.length === 4 ||
  (process.argv.length === 5 && /^-?[0-9]+$/.test(process.argv[4]) && Math.abs(baseline)<=2147483647)) && /^[0-9]+$/.test(process.argv[3]) &&
  windowSize >= 16 && windowSize <= 262144
if (process.argv.length !== 2 && !check && !clip && !drift) {
  console.error("usage: node cli.cjs [--check|--clip|--drift WINDOW [BASELINE]]"); process.exit(2)
}
let seen = false
input.on('line', line => {
  if (!line.trim()) return
  seen = true
  const output = drift ? api.drift_at(line, windowSize, baseline) : clip ? api.clip(line) : api.run(line)
  console.log(output)
  if (output === 'null') process.exitCode = 2
  else if (check && !JSON.parse(output).reliable && !process.exitCode) process.exitCode = 1
})
input.on('close',()=>{if (!seen) process.exitCode = 2})
