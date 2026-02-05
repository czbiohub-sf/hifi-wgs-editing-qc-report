# Design System

> Extracted from WGS QC Report HTML templates

## Direction

Medical/scientific report design. Clean, minimal, printable. Semantic color system for validation states (good/caution/bad). Standards-compliant HTML with inline styles.

---

## Tokens

### Spacing

```
5px   — tight (accordion margins, tooltip padding)
8px   — standard (table cells, component padding)
10px  — medium (tab vertical padding)
15px  — comfortable (warning box, tab horizontal)
20px  — loose (table margins, section spacing)
```

### Radius

```
3px — tabs
5px — warning boxes, cards
```

### Colors

**Validation States:**
```
Good:
  bg: #d4edda
  text: #155724

Caution:
  bg: #fff3cd
  text: #856404

Bad:
  bg: #f8d7da
  text: #721c24
```

**UI Elements:**
```
Table border: #ddd
Table header: #f2f2f2
Strong border: #bbb
Link: #007bff
Tooltip/Warning bg: #fff3cd
Tooltip border: #ccc
Warning border: #ffc107

Gene details:
  header: #e8e8f8
  cell: #f2f2f8

Accordion:
  summary: #f8f9fa
  hover: #e9ecef
  details: #e3f2fd
```

### Depth

**Strategy:** Borders only (no shadows)

```
Standard: 1px solid #ddd
Emphasis: 2px solid (black, #ffc107, #bbb)
```

**Exception:** Interactive floating UI (dropdowns, popups) may use `box-shadow` to convey layer depth where borders alone are insufficient. Example: `snv-table-interactive.html.jinja` column menu.

---

## Patterns

### Table

```html
<table>
  <tr>
    <th>Header</th>
    <td>Cell</td>
    <td class="val-good">Good value</td>
    <td class="val-caution">Caution value</td>
    <td class="val-bad">Bad value</td>
  </tr>
</table>
```

**Style:**
```css
table {
  border-collapse: collapse;
  margin: 20px 0;
}
th, td {
  border: 1px solid #ddd;
  padding: 8px;
}
th {
  background-color: #f2f2f2;
  text-align: left;
}
```

### Warning Box

```html
<div class="warning-box">
  <strong>⚠ Warning Title</strong>
  <p>Warning message content</p>
</div>
```

**Style:**
```css
.warning-box {
  background-color: #fff3cd;
  border: 2px solid #ffc107;
  border-radius: 5px;
  padding: 15px;
  margin: 20px 0;
  color: #856404;
}
```

### Tooltip Button

```html
<button class="tipbtn">🛈</button>
<p role="tooltip">Tooltip content</p>
```

**Style:**
```css
button.tipbtn {
  background: none;
  border: none;
  color: #007bff;
  cursor: pointer;
  font-size: 1em;
  padding: 0;
  position: relative;
}
[role=tooltip] {
  display: none;
  position: absolute;
  background-color: #fff3cd;
  border: 1px solid #ccc;
  padding: 5px;
  z-index: 100;
}
button.tipbtn:hover + [role=tooltip],
button.tipbtn:focus + [role=tooltip] {
  display: block;
}
```

### Tabs

```html
<ul class="tabs">
  <li>
    <input type="radio" name="tabs" id="tab1" checked>
    <label for="tab1">Tab 1</label>
    <div id="tab-content1" class="tab-content">
      Content 1
    </div>
  </li>
</ul>
```

**Style:**
```css
.tabs label {
  display: block;
  cursor: pointer;
  padding: 10px 15px;
  border: 2px solid black;
  border-bottom: 0;
  border-radius: 3px 3px 0 0;
}
.tabs [id^="tab"]:checked + label {
  background-color: black;
  color: #fff;
}
```

### Accordion (Details/Summary)

```html
<div class="sv-accordion">
  <details class="sv-variant">
    <summary>
      <span>Variant info</span>
    </summary>
    <div class="sv-variant-details">
      Details content
    </div>
  </details>
</div>
```

**Style:**
```css
.sv-variant {
  border: 1px solid #ddd;
  margin-bottom: 5px;
}
.sv-variant summary {
  background-color: #f8f9fa;
  padding: 8px;
  cursor: pointer;
  border-bottom: 1px solid #ddd;
}
.sv-variant summary:hover {
  background-color: #e9ecef;
}
.sv-variant-details {
  background-color: #e3f2fd;
  padding: 8px;
  border-top: 1px solid #ddd;
}
```

---

## Usage Notes

- All styles are inline in `<style>` tags for portability
- Designed for print: sections use `page-break-inside: avoid`
- Semantic validation classes: `.val-good`, `.val-caution`, `.val-bad`
- Minimal dependencies: standards-compliant HTML only
- Font: System default (browser default)
