// @vitest-environment jsdom
import { afterEach, beforeAll, expect, test, vi } from "vitest";
import { cleanup, fireEvent, render, screen, waitFor, within } from "@testing-library/react";
import { MemoryRouter } from "react-router-dom";
import fs from "node:fs";
import App from "../App";
import expected from "../lib/__fixtures__/expected_counts.json";

beforeAll(() => {
  vi.stubGlobal("fetch", async (url: string) => {
    const file = "public/" + String(url).replace(/^\.?\//, ""); // only data/graph.json is fetched
    return { ok: true, status: 200, json: async () => JSON.parse(fs.readFileSync(file, "utf8")) };
  });
});
afterEach(cleanup);

// bySteps[1..3] are the 2-, 3- and 4-step counts
const countFor = (label: string) => {
  const s = expected.find((e) => e.label === label)!.bySteps;
  return `Number of problems possible: ${s[1] + s[2] + s[3]}`;
};
const TOTAL = countFor("all reactions");

// the first render builds the whole reaction graph, which can take a moment on a slow machine
const SLOW = { timeout: 8000 };

const open = () => render(<MemoryRouter initialEntries={["/practice"]}><App /></MemoryRouter>);
const drawings = () => screen.queryAllByRole("img", { name: /^Molecule / });
const chip = (name: string) => screen.getByRole("button", { name });
const summary = () => document.querySelector(".rx-picker summary")!.textContent!;
const reactionBox = (name: string) =>
  screen.getAllByText(name, { selector: ".rx-name" })[0].closest("label")!.querySelector("input")!;

test("shows a problem, reveals the solution, and reacts to settings", async () => {
  open();
  await screen.findByText(TOTAL, undefined, SLOW);
  expect(drawings()).toHaveLength(2); // start and end only

  fireEvent.click(screen.getByLabelText(/View solution/));
  await waitFor(() => expect(drawings().length).toBeGreaterThanOrEqual(5), SLOW); // 2 + path of >= 3 molecules
  expect(document.querySelectorAll(".path .reagent").length).toBeGreaterThanOrEqual(2);

  fireEvent.click(screen.getByText("New Problem"));
  await waitFor(() => expect(drawings()).toHaveLength(2), SLOW); // solution hides again

  fireEvent.click(screen.getByText("Clear"));
  await screen.findByText("Select at least one reaction.", undefined, SLOW);
  expect(drawings()).toHaveLength(0);

  fireEvent.click(screen.getByText("Select all"));
  await screen.findByText(TOTAL, undefined, SLOW);
});

test("a class chip switches all of its reactions on or off", async () => {
  open();
  await screen.findByText(TOTAL, undefined, SLOW);
  const total = Number(summary().match(/of (\d+)/)![1]);

  fireEvent.click(chip("Elimination"));
  await waitFor(() => expect(chip("Elimination").getAttribute("aria-pressed")).toBe("false"));
  expect(summary()).toContain(`(${total - 2} of ${total} selected)`); // Elimination has 2 reactions

  fireEvent.click(chip("Elimination"));
  await waitFor(() => expect(chip("Elimination").getAttribute("aria-pressed")).toBe("true"));
  expect(summary()).toContain(`(${total} of ${total} selected)`);
});

test("one reaction can be unticked in the dropdown; its class chip shows 'some'", async () => {
  open();
  await screen.findByText(TOTAL, undefined, SLOW);
  const total = Number(summary().match(/of (\d+)/)![1]);

  fireEvent.click(reactionBox("Hydration"));
  expect(summary()).toContain(`(${total - 1} of ${total} selected)`);
  expect(chip("Alkenes").getAttribute("aria-pressed")).toBe("mixed");
  await screen.findByText(countFor("all except Hydration"), undefined, SLOW); // matches the Python count

  fireEvent.click(reactionBox("Hydration"));
  expect(chip("Alkenes").getAttribute("aria-pressed")).toBe("true");
  await screen.findByText(TOTAL, undefined, SLOW);
});

test("the class checkbox in the dropdown toggles the whole class", async () => {
  open();
  await screen.findByText(TOTAL, undefined, SLOW);
  const total = Number(summary().match(/of (\d+)/)![1]);

  fireEvent.click(screen.getByLabelText("All Elimination reactions"));
  expect(summary()).toContain(`(${total - 2} of ${total} selected)`);
  expect(chip("Elimination").getAttribute("aria-pressed")).toBe("false");

  fireEvent.click(reactionBox("E2 Bulky Base")); // one back on -> the checkbox is now mixed
  expect((screen.getByLabelText("All Elimination reactions") as HTMLInputElement).indeterminate).toBe(true);
  expect(chip("Elimination").getAttribute("aria-pressed")).toBe("mixed");
});

test("search narrows the list, and 'Clear shown' only affects what is shown", async () => {
  open();
  await screen.findByText(TOTAL, undefined, SLOW);
  const total = Number(summary().match(/of (\d+)/)![1]);

  fireEvent.change(screen.getByLabelText("Search reactions"), { target: { value: "hydroboration" } });
  const shown = Array.from(document.querySelectorAll(".rx-group li .rx-name")).map((n) => n.textContent);
  expect(shown).toContain("Hydroboration-Oxidation");
  expect(shown).toContain("Alkyne Hydroboration-Oxidation");
  expect(shown.length).toBeLessThan(6);

  fireEvent.click(screen.getByText("Clear shown"));
  expect(summary()).toContain(`(${total - shown.length} of ${total} selected)`);

  fireEvent.change(screen.getByLabelText("Search reactions"), { target: { value: "zzzz" } });
  expect(screen.getByText("No reactions match.")).toBeTruthy();
  expect(within(document.querySelector(".rx-panel")!).queryAllByRole("checkbox")).toHaveLength(0);
});
