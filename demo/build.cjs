const fs = require('node:fs')
const api = fs.readFileSync('_build/js/release/build/bridge/bridge.js','utf8')
const page = fs.readFileSync('demo/index.html','utf8')
fs.writeFileSync('demo.html',page.replace('/* CORE */',()=>api.replaceAll('</script', '<\\/script')))
