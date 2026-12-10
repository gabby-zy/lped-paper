-- pandoc Lua filter for the .docx version of main.tex:
--   * numbers the display equations written as \begin{equation}...\end{equation} and resolves \eqref
--   * puts each numbered equation into a 3-column table (equation centred, number at the right)
--   * maps the semantic environments of main.tex (pandoc Divs) to Word paragraph styles

local labels, count = {}, 0

local function parse_math(s)
  local numbered = s:find('\\begin{equation}', 1, true) ~= nil
  local label
  s = s:gsub('\\begin{equation}', ''):gsub('\\end{equation}', '')
  s = s:gsub('\\label{([^}]*)}', function(l) label = l return '' end)
  s = s:gsub('^%s+', ''):gsub('%s+$', '')
  return s, numbered, label
end

local function styled(blocks, style)
  return pandoc.Div(blocks, pandoc.Attr('', {}, { ['custom-style'] = style }))
end

local function trim(inlines)
  while #inlines > 0 and (inlines[1].t == 'Space' or inlines[1].t == 'SoftBreak') do table.remove(inlines, 1) end
  while #inlines > 0 and (inlines[#inlines].t == 'Space' or inlines[#inlines].t == 'SoftBreak') do table.remove(inlines) end
  return inlines
end

local function equation_table(math, num)
  local rows = { { {}, { pandoc.Plain({ math }) }, { pandoc.Plain({ pandoc.Str('(' .. num .. ')') }) } } }
  local simple = pandoc.SimpleTable({}, { pandoc.AlignLeft, pandoc.AlignCenter, pandoc.AlignRight }, { 0.08, 0.84, 0.08 }, {}, rows)
  return pandoc.utils.from_simple_table(simple)
end

local numbered_seen = 0

-- splits a paragraph at display equations
local function split_para(p)
  local has = false
  for _, el in ipairs(p.content) do
    if el.t == 'Math' and el.mathtype == 'DisplayMath' then has = true break end
  end
  if not has then return nil end
  local out, cur, after_eq = {}, {}, false
  local function flush()
    cur = trim(cur)
    if #cur > 0 then
      local para = pandoc.Para(cur)
      if after_eq then out[#out + 1] = styled({ para }, 'BodyContinued') else out[#out + 1] = para end
    end
    cur = {}
  end
  for _, el in ipairs(p.content) do
    if el.t == 'Math' and el.mathtype == 'DisplayMath' then
      flush()
      local text, numbered = parse_math(el.text)
      local math = pandoc.Math('DisplayMath', text)
      if numbered then
        numbered_seen = numbered_seen + 1
        out[#out + 1] = equation_table(math, numbered_seen)
      else
        out[#out + 1] = styled({ pandoc.Para({ math }) }, 'BodyContinued')
      end
      after_eq = true
    else
      cur[#cur + 1] = el
    end
  end
  flush()
  return out
end

local style_of = {
  cntitle = 'CNTitle', cnauthors = 'CNAuthors', cnaffil = 'CNAffil',
  cnabstract = 'CNAbstract', cnkeywords = 'CNAbstract', clcline = 'CNAbstract',
  entitle = 'ENTitle', enauthors = 'ENAuthors', enaffil = 'ENAffil',
  enabstract = 'ENAbstract', enkeywords = 'ENAbstract',
  figcap = 'FigCaption', tabcap = 'TabCaption', tabnote = 'TabNote',
  firstpagenote = 'FirstPageNote', algobox = 'AlgoBox', statement = 'BodyText',
}

local function reference_paragraphs(div)
  -- \refheading is a layout macro of seupaper.sty that pandoc does not see: the heading is added here
  local out = { pandoc.Header(1, { pandoc.Str('参考文献（References）') }, pandoc.Attr('references', { 'unnumbered' }, {})) }
  for _, blk in ipairs(div.content) do
    if blk.t == 'OrderedList' then
      for i, item in ipairs(blk.content) do
        local inl = { pandoc.Str('[' .. i .. ']'), pandoc.Space() }
        for _, b in ipairs(item) do
          if b.content then for _, x in ipairs(b.content) do inl[#inl + 1] = x end end
        end
        out[#out + 1] = styled({ pandoc.Para(inl) }, 'RefList')
      end
    else
      out[#out + 1] = blk
    end
  end
  return out
end

return {
  { -- pass 1: equation numbers in document order
    Math = function(m)
      if m.mathtype == 'DisplayMath' then
        local _, numbered, label = parse_math(m.text)
        if numbered then
          count = count + 1
          if label then labels[label] = count end
        end
      end
    end,
  },
  { -- pass 2: references, equations, styles
    Link = function(l)
      local kind = l.attributes['reference-type']
      if kind == 'eqref' or kind == 'ref' then
        local n = labels[l.attributes['reference']]
        if n then
          if kind == 'eqref' then return pandoc.Str('(' .. n .. ')') end
          return pandoc.Str(tostring(n))
        end
      end
    end,
    Para = function(p) return split_para(p) end,
    RawBlock = function(r)
      if r.format == 'latex' or r.format == 'tex' then return {} end
    end,
    Div = function(div)
      local cls = div.classes[1]
      if cls == 'reflist' then return reference_paragraphs(div) end
      if cls == 'figbox' then
        -- the paragraph that holds the picture is centred and kept with its caption
        local out = {}
        for _, blk in ipairs(div.content) do
          if blk.t == 'Para' or blk.t == 'Plain' then
            out[#out + 1] = styled({ pandoc.Para(blk.content) }, 'FigureBox')
          else
            out[#out + 1] = blk
          end
        end
        return out
      end
      if cls == 'tabbox' or cls == 'center' then return div.content end
      if cls == 'figcap' or cls == 'tabcap' then
        local english = pandoc.utils.stringify(div):match('^%s*[FT][ia][gb]') ~= nil
        local style = (cls == 'figcap') and 'FigCaption' or 'TabCaption'
        if english then style = style .. 'EN' end
        return styled(div.content, style)
      end
      local style = style_of[cls]
      if style then return styled(div.content, style) end
    end,
    Pandoc = function(doc)
      -- the first-page note becomes a real footnote attached to the end of the CLC line, as in the
      -- journal template (the reference mark is hidden by make_docx.ps1)
      local note, clc
      for i, blk in ipairs(doc.blocks) do
        if blk.t == 'Div' then
          local st = blk.attributes['custom-style']
          if st == 'FirstPageNote' then note = i end
          if st == 'CNAbstract' and pandoc.utils.stringify(blk):find('中图分类号', 1, true) then clc = i end
        end
      end
      if note and clc then
        local note_blocks = {}
        for _, b in ipairs(doc.blocks[note].content) do note_blocks[#note_blocks + 1] = b end
        -- element fields are copied on access, so every level is written back explicitly
        local div = doc.blocks[clc]
        local content = div.content
        local last = content[#content]
        if last and last.content then
          local inlines = last.content
          inlines:insert(pandoc.Note(note_blocks))
          last.content = inlines
          content[#content] = last
          div.content = content
          doc.blocks[clc] = div
          doc.blocks:remove(note)
        end
      end
      return doc
    end,
  },
}
