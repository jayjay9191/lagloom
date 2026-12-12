// One request per JSON line. Run moon build --target js --release first.
const api = require('./_build/js/release/build/bridge/bridge.js')
const input = require('node:readline').createInterface({input:process.stdin, crlfDelay:Infinity})
const flag = process.argv[2]
const windowSize = Number(process.argv[3])
if (process.argv.length !== 2 && (process.argv.length !== 4 || (flag !== '--drift' || !Number.isInteger(windowSize) || windowSize<16 || windowSize>262144))) {
  console.error("usage: node cli.cjs [--drift WINDOW]"); process.exit(2)
}
let seen = false
input.on('line', line => {
  if (!line.trim()) return
  seen = true
  const output = flag ? api.drift(line, windowSize) : api.run(line)
  console.log(output)
  if (output === 'null') process.exitCode = 2
})
input.on('close',()=>{if (!seen) process.exitCode = 2})
