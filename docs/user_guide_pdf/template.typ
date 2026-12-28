// Look of the PDF of the user guide. build_user_guide_pdf.py puts before this file: fingerprint, authors, intro and parts.
#let scarlet = rgb("#BA0C2F")
#let dark = rgb("#70071C")
#let grey = rgb("#646A6E")
#let light = rgb("#DFE3E5")
#let soft = rgb("#F1F3F4")
#set document(title: "GRAVITAS user guide", keywords: ("fingerprint " + fingerprint,), date: none)

// name of the part of a section, from its label
#let part-of(target) = {
  for (name, _, items) in parts { for (_, anchor) in items { if label(anchor) == target { return name } } }
  none
}
#set page(paper: "us-letter", margin: (x: 2.5cm, top: 2.1cm, bottom: 1.9cm),
  header: context if counter(page).get().first() > 1 [
    #set text(9pt, fill: grey)
    GRAVITAS user guide #h(1fr) Version 2.0
    #v(-6pt) #line(length: 100%, stroke: .5pt + light)],
  footer: context if counter(page).get().first() > 1 { align(center, text(9pt, fill: grey, counter(page).display())) })
#let main-font = "Source Sans 3"  // free: github.com/adobe-fonts/source-sans
#set text(font: main-font, size: 10.7pt, lang: "en", fill: rgb("#212325"))
#set par(leading: .62em, spacing: .95em)
#show heading.where(level: 1): it => {
  let part = if it.has("label") { part-of(it.label) }
  // a section of a window starts a page, so that its picture and its steps are seen together
  let long-appendix = part == parts.last().at(0) and it.label in parts.last().at(2).slice(0, 2).map(item => label(item.at(1)))
  if part != none and (part != parts.last().at(0) or long-appendix) { pagebreak(weak: true) }
  block(above: 34pt, below: 14pt, breakable: false, sticky: true, width: 100%, stroke: (bottom: 1.2pt + scarlet),
    inset: (bottom: 6pt))[
    #if part != none [#text(8.5pt, fill: grey, tracking: .06em, upper(part)) #v(-5pt)]
    #text(20pt, fill: scarlet, it.body)]
}
#show heading.where(level: 2): it => block(above: 18pt, below: 9pt, sticky: true, text(13.5pt, fill: dark, it.body))
#set enum(spacing: .72em, body-indent: .6em, numbering: n => box(baseline: -6%, circle(radius: 6.6pt, fill: dark,
  align(center + horizon, text(8.5pt, white, weight: "bold", str(n))))))
#show raw: set text(font: "Menlo", size: 9pt)
#show raw.where(block: false): it => box(fill: soft, inset: (x: 1.5pt), outset: (y: 2.5pt), radius: 2pt, it)
#show raw.where(block: true): set text(size: 8pt)  // no command is broken in two lines: it is copied from the PDF
#show raw.where(block: true): it => block(fill: soft, width: 100%, inset: 8pt, radius: 3pt, breakable: false, it)
#show link: set text(fill: scarlet)
#show table.cell: set align(left)
#show table.cell.where(y: 0): set text(weight: "bold")
#show table.cell.where(y: 0): set strong(delta: 0)
#set table(stroke: (x, y) => (bottom: .5pt + light), inset: (x: 7pt, y: 5.6pt), fill: (x, y) => if y == 0 { soft })
#show table: set par(leading: .5em)
#show table.cell: set par(justify: false)
#show figure.where(kind: table): set align(left)
#show figure: set block(breakable: false)
#let horizontalrule = line(length: 100%, stroke: .5pt + light)
#let shot(path, w, cap) = block(above: 14pt, below: 14pt, breakable: false, width: 100%, align(center)[
  #box(stroke: .6pt + light, radius: 4pt, clip: true, image(path, width: w))
  #v(-4pt) #text(9.5pt, fill: grey, style: "italic", cap)])
#let note(name, colour, body) = block(width: 100%, above: 13pt, below: 13pt, breakable: false,
  fill: colour.lighten(93%), stroke: (left: 3pt + colour), inset: (x: 11pt, y: 9pt), radius: (right: 3pt))[
  #set table(inset: (x: 7pt, y: 4pt))
  #text(9pt, fill: colour, weight: "bold", upper(name)) #v(-4pt) #body]
#let box-note(b) = note("Note", rgb("#4A4F53"), b)
#let box-tip(b) = note("Example", rgb("#0F7B0F"), b)
#let box-important(b) = note("Important", scarlet, b)
#let box-warning(b) = note("Warning", rgb("#C2410C"), b)
#let box-caution = box-warning

// cover: the red banner of the program with its logo and lettering, the kind of document, the authors and the version
#[
  #place(top + left, dx: -2.5cm, dy: 3.2cm, rect(fill: scarlet, width: 21.59cm, height: 5.2cm))
  // the drawing of the logo has an empty edge of .33 cm: with it, the logo and the texts begin at the same distance
  #place(top + left, dx: .57cm, dy: 3.2cm, block(height: 5.2cm, align(horizon, grid(columns: 2, column-gutter: .9cm,
    align: horizon, image("/user_guide_pdf/logo.svg", height: 2.7cm, alt: "Logo of GRAVITAS"),
    image("/user_guide_pdf/wordmark.svg", height: 1.35cm, alt: "GRAVITAS")))))
  #place(top + left, dx: .9cm, dy: 10.2cm)[
    #text(28pt, weight: "bold", fill: rgb("#3C4043"))[User guide]
    #v(.1cm)
    #text(16pt, fill: rgb("#3C4043"))[Adjustment of terrestrial gravity networks]]
  #place(bottom + left, dx: .9cm, dy: -1.2cm, {
    text(12pt, fill: rgb("#3C4043"), authors)
    v(.5cm, weak: true)
    text(12pt, fill: grey)[Version 2.0]
  })
]
#pagebreak()
#block(below: 14pt, width: 100%, stroke: (bottom: 1.2pt + scarlet), inset: (bottom: 6pt),
  text(20pt, fill: scarlet, weight: "bold")[Contents])
#intro
#for (name, description, items) in parts {
  block(above: 15pt, breakable: false)[
    #text(14pt, fill: scarlet, weight: "bold", name) #h(6pt) #text(10.5pt, fill: grey, description)
    #v(-5pt) #line(length: 100%, stroke: .5pt + light) #v(-3pt)
    #grid(columns: (1.1cm, 1fr, auto), row-gutter: 7.5pt,
      ..items.map(((name, anchor)) => {
        let found = name.match(regex("^(\w+)\. (.*)$"))
        let (number, title) = if found == none { ("", name) } else { found.captures }
        (number, link(label(anchor), text(rgb("#212325"), title)),
          context text(grey, str(counter(page).at(label(anchor)).first())))
      }).flatten())]
}
#pagebreak(weak: true)
