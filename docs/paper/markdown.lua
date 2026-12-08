-- Format the LaTeX manuscript for GitHub's Markdown reader.
local sources = {
  glazyrin = {"1", "https://arxiv.org/html/2611.00251v1"},
  lewko = {"2", "https://www.combinatorics.org/ojs/index.php/eljc/article/view/v22i1p32"},
  matic = {"3", "https://arxiv.org/html/2610.13972v2"},
}

local sections = {
  ["sec:geometry"] = "normalized-axes-and-the-phase-estimate",
  ["sec:eight"] = "a-rational-eight-cylinder-packing",
  ["thm:depth"] = "theorem-1",
  ["cor:limits"] = "corollary-2",
  ["thm:endpoint"] = "theorem-3",
  ["thm:eight"] = "theorem-4",
}

local figures = {
  ["fig:ring"] = {1, "../figures/parallel-ring.png"},
  ["fig:packings"] = {2, "../figures/cylinder-packings.png"},
}

local equations = {
  ["eq:phase"] = {"the phase estimate", sections["sec:geometry"]},
  ["eq:first"] = {"the one-scale separation estimate", "the-digit-construction"},
  ["eq:count"] = {"the exact count", "nested-blocks-and-their-clearance"},
}

function Cite(el)
  local citation = el.citations[1]
  local source = assert(sources[citation.id], "Unmapped reference: " .. citation.id)
  local suffix = pandoc.utils.stringify(citation.suffix)
  local label = source[1]
  if suffix ~= "" then
    label = label .. ", " .. suffix
  end
  return pandoc.Link("[" .. label .. "]", source[2])
end

function Link(el)
  local reference = el.attributes.reference
  if not reference then
    return
  end
  local equation = equations[reference]
  if equation then
    return pandoc.Link(equation[1], "#" .. equation[2])
  end
  local figure = figures[reference]
  if figure then
    return pandoc.Link(el.content, figure[2])
  end
  return pandoc.Link(el.content, "#" .. assert(sections[reference], "Unmapped label: " .. reference))
end

function Header(el)
  el.level = el.level + 1
  return el
end

function Div(el)
  if el.classes:includes("thebibliography") then
    el.content:remove(1)
    el.content:insert(1, pandoc.Header(2, "References"))
    return el.content
  end
  if el.classes:includes("center") then
    return el.content
  end
  if el.classes:includes("theorem") or el.classes:includes("corollary") then
    local paragraph = el.content[1]
    local label = pandoc.utils.stringify(paragraph.content[1])
    local inlines = paragraph.content
    inlines:remove(1)
    inlines:remove(1)
    while inlines[1] and inlines[1].tag == "Space" do
      inlines:remove(1)
    end
    paragraph.content = inlines:walk({Emph = function(emphasis) return emphasis.content end})
    el.content[1] = paragraph
    el.content:insert(1, pandoc.Header(3, label))
    return el.content
  end
end

function Figure(el)
  local caption = el.caption.long[1].content
  local figure = assert(figures[el.identifier], "Unmapped figure: " .. el.identifier)
  local label = pandoc.Inlines({pandoc.Str("Figure " .. figure[1] .. "."), pandoc.Space()})
  return {
    pandoc.Para(pandoc.Image(pandoc.utils.stringify(caption), figure[2])),
    pandoc.Para(pandoc.Emph(label .. caption)),
  }
end

local function standalone_math(el)
  local blocks, text = pandoc.List(), pandoc.Inlines({})

  local function flush()
    if text[#text] and text[#text].tag == "Space" then
      text:remove()
    end
    if #text > 0 then
      blocks:insert(pandoc.Para(text))
    end
    text = pandoc.Inlines({})
  end

  for _, inline in ipairs(el.content) do
    if inline.tag == "Math" and inline.mathtype == "DisplayMath" then
      flush()
      inline.text = inline.text
        :gsub("\\begin{equation}%s*", "")
        :gsub("%s*\\end{equation}", "")
        :gsub("\\label%b{}%s*", "")
        :gsub("{align%*}", "{aligned}")
      blocks:insert(pandoc.Para({inline}))
    elseif #text > 0 or inline.tag ~= "Space" then
      text:insert(inline)
    end
  end
  flush()
  return blocks
end

function Pandoc(doc)
  local title = doc.meta.title
  local author = doc.meta.author[1]
  local abstract = doc.meta.abstract
  doc.blocks = pandoc.List({pandoc.Header(1, title), pandoc.Para(pandoc.Emph(author)),
                            pandoc.Header(2, "Abstract")}) .. abstract .. doc.blocks
  return doc
end

return {
  {Cite = Cite, Link = Link, Header = Header},
  {Div = Div, Figure = Figure},
  {Para = standalone_math},
  {Pandoc = Pandoc},
}
