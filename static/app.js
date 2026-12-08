const payloadInput = document.querySelector("#payload");
const analyzeButton = document.querySelector("#analyze");
const demoButton = document.querySelector("#load-demo");
const errorBox = document.querySelector("#error");

function chips(elementId, values) {
  const container = document.querySelector(`#${elementId}`);
  container.replaceChildren(...values.map((value) => {
    const chip = document.createElement("span");
    chip.className = "chip";
    chip.textContent = value;
    return chip;
  }));
}

function render(result) {
  document.querySelector("#empty-state").hidden = true;
  document.querySelector("#result-content").hidden = false;
  document.querySelector("#metric-total").textContent = result.summary.candidate_count;
  document.querySelector("#metric-eligible").textContent = result.summary.eligible_count;
  document.querySelector("#metric-selected").textContent = result.summary.selected_count;
  document.querySelector("#metric-score").textContent = result.portfolio.aggregate_score.toFixed(3);
  if (!result.summary.selected_count) document.querySelector("#metric-score").textContent = "—";
  document.querySelector("#case-label").textContent = `${result.case.case_id} · ${result.case.genome_build}`;
  chips("selected-targets", result.portfolio.selected_ids);
  chips("hla-coverage", result.portfolio.hla_coverage);
  chips("clone-coverage", result.portfolio.clone_coverage);

  const selected = new Set(result.portfolio.selected_ids);
  const rows = result.ranked_candidates.map((item, index) => {
    const row = document.createElement("tr");
    const candidate = item.candidate;
    const decision = item.eligible
      ? item.rationale.join(" · ")
      : item.gate_failures.join(" · ");
    row.innerHTML = `
      <td>${index + 1}</td>
      <td><span class="candidate-name"></span><span class="candidate-sub"></span></td>
      <td>${candidate.event_type}</td>
      <td class="score">${item.score.toFixed(3)}</td>
      <td>${(100 * item.evidence_coverage).toFixed(0)}%</td>
      <td><span class="status ${item.eligible ? "pass" : "fail"}">${selected.has(candidate.candidate_id) ? "selected for review" : item.eligible ? "review eligible" : "needs evidence"}</span></td>
      <td class="trace"></td>`;
    row.querySelector(".candidate-name").textContent = `${candidate.gene} · ${candidate.candidate_id}`;
    row.querySelector(".candidate-sub").textContent = candidate.protein_change || "No protein annotation";
    row.querySelector(".candidate-sub").textContent += item.missing_features.length ? ` · ${item.missing_features.length} missing features` : "";
    if (item.eligible) {
      row.querySelector(".trace").textContent = decision;
    } else {
      const details = document.createElement("details");
      const summary = document.createElement("summary");
      summary.textContent = `${item.gate_failures.length} unmet requirements`;
      const list = document.createElement("ul");
      list.replaceChildren(...item.gate_failures.map((reason) => {
        const entry = document.createElement("li");
        entry.textContent = reason;
        return entry;
      }));
      details.append(summary, list);
      row.querySelector(".trace").append(details);
    }
    return row;
  });
  document.querySelector("#candidate-table").replaceChildren(...rows);
  document.querySelector("#provenance").textContent = JSON.stringify(result.provenance, null, 2);
}

async function loadDemo() {
  errorBox.hidden = true;
  document.querySelector("#result-content").hidden = true;
  document.querySelector("#empty-state").hidden = false;
  const response = await fetch("/examples/demo_case.json");
  payloadInput.value = JSON.stringify(await response.json(), null, 2);
}

async function loadReference() {
  errorBox.hidden = true;
  document.querySelector("#result-content").hidden = true;
  document.querySelector("#empty-state").hidden = false;
  try {
    const response = await fetch("/examples/hcc1395_reference.json");
    if (!response.ok) throw new Error("Reference case is not installed. See the public-data import instructions.");
    payloadInput.value = JSON.stringify(await response.json(), null, 2);
  } catch (error) {
    errorBox.textContent = error.message;
    errorBox.hidden = false;
  }
}

async function analyze() {
  errorBox.hidden = true;
  analyzeButton.disabled = true;
  analyzeButton.textContent = "Analyzing…";
  try {
    const payload = JSON.parse(payloadInput.value);
    const response = await fetch("/api/analyze", {
      method: "POST",
      headers: {"Content-Type": "application/json"},
      body: JSON.stringify(payload),
    });
    const result = await response.json();
    if (!response.ok) throw new Error(result.error || "Analysis failed");
    render(result);
  } catch (error) {
    document.querySelector("#result-content").hidden = true;
    document.querySelector("#empty-state").hidden = false;
    errorBox.textContent = error.message;
    errorBox.hidden = false;
  } finally {
    analyzeButton.disabled = false;
    analyzeButton.textContent = "Analyze candidates";
  }
}

demoButton.addEventListener("click", loadDemo);
document.querySelector("#load-reference").addEventListener("click", loadReference);
analyzeButton.addEventListener("click", analyze);
loadDemo();
