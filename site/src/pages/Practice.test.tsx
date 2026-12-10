// @vitest-environment jsdom
import { afterEach, beforeAll, expect, test, vi } from "vitest";
import { cleanup, fireEvent, render, screen, waitFor } from "@testing-library/react";
import { MemoryRouter } from "react-router-dom";
import fs from "node:fs";
import App from "../App";
import expected from "../lib/__fixtures__/expected_counts.json";

beforeAll(() => {
  vi.stubGlobal("fetch", async (url: string) => {
    const file = "public/" + String(url).replace(/^\.?\//, "");  // only data/graph.json is fetched
    return { ok: true, status: 200, json: async () => JSON.parse(fs.readFileSync(file, "utf8")) };
  });
});
afterEach(cleanup);

// first fixture = all reaction classes; bySteps[1..3] are the 2-, 3- and 4-step counts
const all = expected[0].bySteps;
const TOTAL = `Number of problems possible: ${all[1] + all[2] + all[3]}`;

// the first render builds the whole reaction graph, which can take a moment on a slow machine
const SLOW = { timeout: 8000 };

const open = () => render(<MemoryRouter initialEntries={["/practice"]}><App /></MemoryRouter>);
const drawings = () => screen.queryAllByRole("img", { name: /^Molecule / });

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
  await screen.findByText("Select at least one reaction class.", undefined, SLOW);
  expect(drawings()).toHaveLength(0);

  fireEvent.click(screen.getByText("Select all"));
  await screen.findByText(TOTAL, undefined, SLOW);

  fireEvent.click(screen.getByRole("button", { name: "Grignard" })); // deselect one class
  await waitFor(() => expect(screen.queryByText(TOTAL)).toBeNull(), SLOW);
});
