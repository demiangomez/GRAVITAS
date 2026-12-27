-- Boxes for the alerts of GitHub, and images at the scale of the window (two pixels per point), all with the same text size
local kinds = {"note", "tip", "important", "warning", "caution"}

function Figure(f)
  local image
  f:walk({Image = function(i) image = i end})
  local file = assert(io.open(image.src, "rb"), "image not found: " .. image.src)
  local a, b, c, d = file:read(24):byte(17, 20)
  file:close()
  local pixels = ((a * 256 + b) * 256 + c) * 256 + d
  local width = math.max(math.min(pixels / 2 * 0.0165, 14.6), 9.5)
  if image.src:find("loocv") then width = 9.5 end
  return pandoc.RawBlock("typst", string.format(
    '#shot("%s", %.1fcm)[%s]', "/" .. image.src, width, pandoc.utils.stringify(f.caption.long)))
end

function Div(d)
  for _, kind in ipairs(kinds) do
    if d.classes:includes(kind) then
      local out = {pandoc.RawBlock("typst", "#box-" .. kind .. "[")}
      for _, block in ipairs(d.content) do
        local first = block.t == "Para" and block.content[1]
        if kind == "tip" and first and first.t == "Strong" and pandoc.utils.stringify(first) == "Example." then
          block.content:remove(1)  -- the box already has this title
          block.content:remove(1)
        end
        if not (block.t == "Div" and block.classes:includes("title")) then table.insert(out, block) end
      end
      table.insert(out, pandoc.RawBlock("typst", "]"))
      return out
    end
  end
end
