// @vitest-environment jsdom
import { afterEach, beforeAll, expect, test, vi } from "vitest";
import { cleanup, fireEvent, render, screen, waitFor } from "@testing-library/react";
import { MemoryRouter } from "react-router-dom";
import fs from "node:fs";
import App from "../App";

beforeAll(() => {
  vi.stubGlobal("fetch", async (url: string) => {
    const file = "public/" + String(url).replace(/^\.?\//, "");
    return { ok: true, status: 200, json: async () => JSON.parse(fs.readFileSync(file, "utf8")) };
  });
});
afterEach(cleanup);

const open = () => render(<MemoryRouter initialEntries={["/practice"]}><App /></MemoryRouter>);
const drawings = () => screen.queryAllByRole("img", { name: /^Molecule / });

test("shows a problem, reveals the solution, and reacts to settings", async () => {
  open();
  await screen.findByText("Number of problems possible: 5649");
  expect(drawings()).toHaveLength(2); // start and end only

  fireEvent.click(screen.getByLabelText(/View solution/));
  await waitFor(() => expect(drawings().length).toBeGreaterThanOrEqual(5)); // 2 + path of >= 3 molecules
  expect(document.querySelectorAll(".path .reagent").length).toBeGreaterThanOrEqual(2);

  fireEvent.click(screen.getByText("New Problem"));
  await waitFor(() => expect(drawings()).toHaveLength(2)); // solution hides again

  fireEvent.click(screen.getByText("Clear"));
  await screen.findByText("Select at least one reaction class.");
  expect(drawings()).toHaveLength(0);

  fireEvent.click(screen.getByText("Select all"));
  await screen.findByText("Number of problems possible: 5649");

  fireEvent.click(screen.getByRole("button", { name: "Grignard" })); // deselect one class
  await waitFor(() => expect(screen.queryByText("Number of problems possible: 5649")).toBeNull());
});
